# Classical dyadic ratio covers for singular Galois characters

Analytical companion, 9 December 2026. The proof auditor proposed the ratio extension of root's regular-character dyadic reader; root independently stressed the original-word output distinction. All four FULL private saved-copy analytical reviews PASS. All four FULL final repository-copy and exact README reviews PASS. No mathematical program, numerical experiment or formal verification is claimed. This is a supplied-binomial reader, not a binomial supplier.

## 1. Verified row relation and exact output

Let K=Q(zeta_(2n)), n>=2 dyadic, R=Z[zeta], Gamma=Gal(K/Q), and pi=1-zeta. Supply an actual fractional ideal I, an original positive rational Gram q on K, a rational B>=0, b in K^times, and a nonzero signed A in Z[Gamma]. The input equation is chi_A(x)=b for x!=0. Its exponents may be written in binary. Supply or acquire an automorphism sigma, an integer m>=1 and T in Z[Gamma] satisfying the EXACT checked identity

    T A=m(sigma-1).                                      (1)

Put E=K^sigma and e=[E:Q]. Rational linear algebra in the regular representation tests whether (1) is possible for a selected sigma and acquires m,T by denominator clearing; minors give polynomial bit height in n and the written A. A failed row-space test reports failure of this interface. No invertibility of A and no nonzero augmentation are assumed. A trivial sigma gives e=n and is permitted but gives no dimension improvement.

There is a deterministic classical operation producing polynomially many rational E-lines whose actual intersections with I contain EVERY capped solution of chi_A(x)=b. All lines and intersections have polynomial written height. Exact original SVP on those intersections costs 2^{O(e)} poly(n,beta+1), where beta includes the original source, equation and any supplied row identity; the exponent on beta is absolute. The complete cover and this ORIGINAL-WORD search need only binary A, not its numerical coefficient sum.

If a capped binomial solution exists, this returns some nonzero ORIGINAL word through B. If the binomial retains an original minimum through B, comparing all section minima returns an original minimum. Extra lines may contain shorter words which do not satisfy the equation, so no final binomial test is imposed in this contract. Exhausting the cover without a capped word certifies no capped binomial solution; it certifies an empty original cap only under an independently supplied cap-coverage premise. A least relation-zero or complete capped solution list is not asserted. An optional exact-zero refinement is given in Section5.

## 2. Original bounds, all valuations, and the finite unit presentation

For B=0 the homogeneous cap has no nonzero word. Otherwise choose d,H>=1 with dI subset R and every coefficient of dx bounded by H on q(x)<=B, using the inverse original Gram. Set J=(nH)^n. The signed negacyclic multiplication matrix for dx and its adjugate show that every reduced rational coefficient of sigma(x)/x has numerator and positive denominator at most J. Also every genuine y=dx has

    0<=t=v_pi(y)<=T0=ceil(n log_2(nH)).                   (2)

These bounds have polynomial logarithmic height; T0 itself is polynomial in binary input. No minimum or source word is acquired to compute them.

Write a=aug(A), d_v=n v_2(d), v_b=v_pi(b). If a!=0, the only possible t is v_b/a+d_v; reject if it is not an integer in(2). If a=0, reject when v_b!=0, and otherwise process EVERY integer t in(2). Thus the zero-augmentation case adds only polynomially many branches. Computing v_b uses the one known dyadic prime, not integer factoring.

For each retained t put d_0=d/pi^(d_v), b_0=b/pi^(v_b), and epsilon_gamma=gamma(pi)/pi. These are local units. If y=pi^t u, the exact normalized equation is

    chi_A(u)=B_t,
    B_t=b_0 d_0^a product_gamma epsilon_gamma^(-t a_gamma).
                                                               (3)

The valuation equation makes the omitted pi-power equal to one. Evaluate the unit factors by signed binary powers at the precision below. Choose the least integer L>=2 with 2^L>2J^2, put M=nL>n and N=M+n v_2(m). Then pi^M R=2^L R, and N is polynomial in the written input.

The entire local unit group is U_1=1+pi R_pi. The exact finite presentation of U_1/U_N uses g_i=1+pi^i, 1<=i<N. Greedy successive residues in U_i/U_(i+1)=F_2 express every unit uniquely as product g_i^(c_i), c_i in {0,1}. Decompose g_i^2 using later generators. The resulting triangular relations have diagonal2 and determinant2^(N-1), equal to the actual group order, so they are complete. Compute each Galois action on generators by the same greedy procedure. HNF/SNF then solves chi_A(u)=B_t modulo pi^N in polynomial bit time in n,N,log(1+sum|a_gamma|),beta. This solves a finite linear congruence, not an oracle discrete logarithm or an enumeration of the exponential unit group. Retain one particular solution u_0 for every successful t; a failed congruence discards that t.

## 3. The ratio ambiguity is only a root of unity

If u is a genuine normalized solution, let v=u/u_0 using any local unit lift of u_0. Then chi_A(v) lies in U_N. The identity(1), and the logarithm homomorphism commuting with Gamma, give

    m log(sigma(v)/v)=T log(chi_A(v)) in pi^N R_pi,
    log(sigma(v)/v) in pi^M R_pi,
    sigma(v)/v in mu_(2n) U_M.                            (4)

The last step uses M>n, where logarithm and exponential are inverse, and ker(log on U_1)=mu_(2n). No assertion log(U_1) subset pi R_pi is needed. Root's regular-reader proof establishes these facts explicitly: successive squaring enters U_(n+1), so zero-log units are torsion, and the local cyclotomic degree bounds their orders by2n. T has integral signed coefficients, so it preserves pi^N under the additive Galois action. Thus every genuine original ratio delta=sigma(x)/x has one of the residues

    delta = epsilon_sigma^t sigma(u_0)/u_0 * zeta^j
                  modulo pi^M,  0<=j<2n.                (5)

Trying all phases is safe even if some do not lie in the exact modular kernel. The rational d cancels in sigma(x)/x. All inversions in(5) are of local units.

A genuine delta is a dyadic local unit because sigma preserves the unique dyadic valuation. Since R tensor Z_2 is the full ring of integers of K_pi, its rational power-basis coefficients lie in Z_2: their reduced denominators are ODD. Consequently their residues modulo pi^M=2^L R have unique bounded rational reconstructions with numerator and denominator at most J. Uniqueness follows from 2^L>2J^2. Apply the ordinary extended-Euclidean rational reconstruction to each coordinate of(5), rejecting failures. Every genuine ratio survives, without any coprimality guess about N(dx). False phases may produce unrelated bounded rational proposals; these only add lines.

## 4. Actual source sections and original minimum retention

For each retained delta compute U_delta=ker_Q(sigma-delta). It is zero or an E-line: ratios of two nonzero solutions are fixed by sigma, and any E-multiple of one solution is a solution. Reject zero kernels and compute the actual saturated L_delta=I intersect U_delta by rational equations and integer normal forms. Restrict the original Gram. These are genuine sublattices of the source, not projections or abstract ideal representatives.

Run deterministic exact SVP on every L_delta and retain words through B. If a binomial solution x was present, its genuine delta and line are present, and that line has a minimum no longer than x. Therefore original-minimum retention is complete when the binomial covers a minimum. DO NOT test the returned shorter word against chi_A(x)=b in this contract: chi_A can vary along E-multiples, and that test could erase the true covered line. All returned words instead satisfy exact original membership and energy tests.

At the least retained grade, all section ties can be listed by exact CVP in all 3^e classes modulo3L_delta and deduplicated. Two distinct shortest words in one winning section cannot share a class. If the binomial covers the whole original first shell, all original minima are included. If it covers only one minimum, the output still gives the original minimum grade and some attaining words; the remaining original minima need not be covered. No listing through an arbitrary binary-large radius is claimed.

There are at most 2n(T0+1) line proposals, and only2n when a!=0. All finite unit systems, failed reconstructions, zero kernels and source/cap checks have polynomial original-height cost. The intersection dimensions are e, so [Micciancio--Voulgaris](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi.pdf) gives the advertised 2^{O(e)} poly(n,beta+1) classical search and all-ties cost. The rational Gram implementation uses exact inner products, not algebraic Cholesky coordinates. No original binomial power product is evaluated on output, which is why this cover/search bound permits binary exponents.

## 5. Automatic fixed field, small taps, and precise scope

The useful fixed field can also be acquired from A rather than supplied. Compute

    H_A={gamma in Gamma: gamma-1 belongs to A Q[Gamma]}.
                                                               (6)

Test its n memberships by rational convolution solves. This is a subgroup: the ideal A Q[Gamma] contains gamma eta-1=gamma(eta-1)+(gamma-1) whenever it contains both differences, and it also contains inverse differences. Every subgroup of the dyadic group Gamma=C_2 times a cyclic2-group has at most two generators. Enumerating pairs in the finite group table finds generators sigma_1,...,sigma_l with l<=2 in polynomial time, without discrete logarithms. Each successful rational solve supplies m_j>=1 and T_j in Z[Gamma] with T_j A=m_j(sigma_j-1), of polynomial bit height. The source dimension n=2 and cyclic/trivial cases simply require fewer generators.

For nontrivial H_A, use the SAME normalized local equation(3) and one particular u_0 per t, but choose N=M+max_j n v_2(m_j). Equation(4) then holds for each ratio sigma_j(v)/v. Enumerate their at most(2n)^l phase tuples, reconstruct each bounded ratio, and intersect all rational kernels sigma_j-delta_j. The nonzero intersection is a single E_A=Fix(H_A)-line, by the same ratio argument. Thus the automatic version acquires at most(2n)^2(T0+1) actual E_A-line proposals and costs 2^{O(e_A)} poly(n,beta+1), where e_A=n/|H_A|. Its A-dependence remains BINARY: no original forward binomial test is performed. If H_A is trivial, take the whole field as the one line and e_A=n; this gives no general quasipolynomial algorithm. A=0, if permitted as an extra input case, is handled directly by comparing b with1 and has the same trivial-field-dimension bound.

The tracked SMALL_TAP_BINOMIAL_LINE_COVERS proves that a nonzero A supported at distinct positive odd tap indices at most d_tap<2n has a suitable standard subfield E of degree at most2d_tap and a rational identity r A=sigma-1. Clearing denominators gives(1). It uses independence of primitive dyadic character values above conductor4d_tap and rational semisimplicity. Its ratio reconstruction instead factors ideals quantumly. The present dyadic presentation replaces that step classically, while preserving its precise ORIGINAL-WORD/line-cover output. If its chosen E=K, direct original SVP is the stated rank-n fallback and already fits e<=2d_tap. This is a reader improvement for a supplied small-tap binomial, not a theorem producing that binomial on every input.

There is an OPTIONAL stronger output when the image of A in Z[Gamma/<sigma>] is zero, checked by summing its coefficients on each coset. Then chi_A(t)=1 for every t in E^times. The binomial is constant on each nonzero E-line. One exact forward check on a shortest section word can therefore accept or reject the entire line without losing any equation solution. With numerical S=1+sum|a_gamma| charged for those checks, the same construction returns the least capped binomial-zero grade and all its ties, or certifies none. This sufficient coset-sum condition is not automatic from(1). No stronger exact-zero contract is used in Sections1--4.

The immediate local input is [CLASSICAL_DYADIC_INVERSION_OF_REGULAR_GALOIS_CHARACTERS](CLASSICAL_DYADIC_INVERSION_OF_REGULAR_GALOIS_CHARACTERS.md), frozen81 SHA256 c2e2fbdf9896c669fe6ba0de2a9fb18b1e623d79ab8cfb5c28e51b34b7a34bbe, FULL read including the shifted-zero guard and exact logarithm citation. Its finite presentation and local torsion argument are reproduced above. [Keith Conrad, Section8 Theorems8.5,8.7,8.13](https://kconrad.math.uconn.edu/blurbs/gradnumthy/infseriespadic.pdf) was directly reopened for the homomorphism and deep inverse statements. No logarithm is numerically evaluated by the algorithm.

The exact small-tap predecessor is [SMALL_TAP_BINOMIAL_LINE_COVERS](SMALL_TAP_BINOMIAL_LINE_COVERS.md), SHA256 d2d7e0159b4529e59f3da3c6c5cf7c150dd9a71bb1fc62ed3ab3ccba10f69bf8, FULL read. The published [binary unit-tag reader](CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT.md), frozen78 SHA256 6581928795dad6bbe216dab54eece6cb6554985202b860874cd4cd1465cf8850, supplies the same cap-adjugate rational bound and exact original-line operations; unlike its special homogeneous relation, a general singular binomial does not remain constant on those lines. All coverage, original-Gram and output distinctions are retained.

Review record: all four FULL private analytical reviews through (6), Sections1--5 PASS. All four FULL final repository-copy and exact README reviews PASS. No mathematical execution or formal verification is claimed.
