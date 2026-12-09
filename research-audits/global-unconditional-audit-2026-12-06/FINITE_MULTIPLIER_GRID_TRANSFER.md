# Finite multiplier grids and certified scale recovery

Analytical research note, 2026-12-08. The core main proof and Appendix A each received four full working-copy reviews. The final combined source, including the illustrative example, received full saved-copy reviews from root, proof auditor, Socratic peer and results auditor: all PASS. Mathematics and citations are frozen. No mathematical programs or experiments were run.

The operation below acquires additional equations by a finite-grid density argument. Its input is an already certified equation bank. It does not supply that bank or prove that a shared-Witt bank has a relation on three taps. The complete three-tap branch uses the existing two-atom geometry and binomial arithmetic; those inherited parts are identified explicitly. Appendix A gives a general-tap linear transporter test and a rank/matroid condition guaranteeing a dominant-binomial readout. Neither readout condition is asserted to pass uniformly.

## 1. Written input and the exact transfer

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=O_K, and let L be any projective R-module with positive J-invariant quadratic energy q, where J is multiplication by zeta_(2n). Use a written K-chart of rank r. For each positive odd tap a in a finite set A, let X_(a,j), 1<=j<=r, represent sigma_a(x_j), where sigma_a(zeta)=zeta^a. Give each X_(a,j) weight a.

Supply a finite written bank of K-polynomials f in these variables, each of weighted degree at most D, with the verified guarantee

    f((sigma_a x_j)_(a,j))=0 for every x in L with q(x)<=dB.       (1)

Here d>=1 is an integer and B>=0 is rational. Set h=2^ceil(log_2 d), taking h=1 for d=1. Assume

    D < 2n/h.                                                    (2)

For each f expand the polynomial

    f((Y_(a,j) (Z_1^a+...+Z_d^a))_(a,j))
                = sum_k C_(f,k)(Y) Z^k.                         (3)

Every coefficient C_(f,k) vanishes on every original x in L with q(x)<=B. It has weighted degree at most D and uses only monomials already present in f. This is an unconditional certificate-transfer operation on the supplied bank, including empty input balls.

In particular d=2 gives EXACT 2B-to-B transfer under D<n. There is no strict energy slack and no promise that one can sample a short multiplier.

## 2. Why enough of the finite multiplier grid is short

Let H be the first d columns of the h-by-h Sylvester sign matrix. Its entries are +/-1 and H^T H=h I_d. This follows inductively from the block construction [[H,H],[H,-H]]. For a fixed x with q(x)<=B and any tuple xi=(xi_1,...,xi_d) in mu_(2n)^d, the quadratic parallelogram identity gives

    sum_(u=1)^h q(x sum_(i=1)^d H_(u,i) xi_i)
                       = h d q(x) <= h d B.                     (4)

Thus at least one row has energy at most dB. For every fixed row, the sign change xi_i -> H_(u,i)xi_i permutes the root grid. Counting the pairs (xi,row) shows that at least a 1/h fraction of all xi satisfy q(x sum_i xi_i)<=dB.

All these scalar multiples are original L-words because their multipliers belong to R. At each such point, (1) says that the specialization of (3) at Y_(a,j)=sigma_a(x_j) vanishes. This specialization is a polynomial in d variables of TOTAL degree at most D: a monomial of tap weight w becomes a homogeneous polynomial of degree w.

A nonzero polynomial of total degree at most D on a product of m-element subsets of a characteristic-zero field has at most D/m of its grid points as zeros. For the induction, write its degree in the last variable as e; the leading coefficient has total degree at most D-e. Induction bounds the exceptional base points by (D-e)m^(d-2). Allowing all m roots on those fibres and at most e on each other fibre gives at most Dm^(d-1) zeros. The one-variable start is the ordinary root bound. This applies to the root grid with m=2n, without requiring the points to be rational.

By (2), D/(2n)<1/h. The specialization must therefore be the zero polynomial, proving every coefficient equation in (3). No individual short grid point was acquired or selected in this argument.

For d=2 one may use the exact pairing directly:

    q(x(xi+eta))+q(x(xi-eta))=4q(x)<=4B.

At least half the paired points are short, giving precisely D<n. Neither this argument nor the general sign matrix requires h<=2n; the degree condition controls the allowable parameters.

## 3. Acquisition cost and repeated transfers

Let N be the number of distinct monomials in the written bank, including all tracks, and let beta denote its total written bit length with the original lattice/metric data. For a monomial with exponents j_(a,j), its multiplier polynomial is

    chi_j(Z)=product_a (Z_1^a+...+Z_d^a)^(sum_j j_(a,j)).

There are at most M_d=binom(D+d,d) possible parameter monomials. The chi_j can be expanded by repeated multiplication, with at most D factors per original monomial. A safe cost is O(N D d M_d) coefficient operations plus accumulation for all written bank coefficients. The positive integer expansion coefficients sum to d^(sum_(a,j) j_(a,j))<=d^D, so their bit length is O(D log(d+1)). All field arithmetic and original coefficient heights are charged. No physical monomial outside the original N-column dictionary is created.

If D,d and log N are polylogarithmic in n, this cost is quasipolynomial in n and polynomial in the original binary height. A smaller explicitly written expansion may be used, but a circuit alone does not remove the coefficient-size charge. New equations are exact K-linear zero equations; their coefficients need NOT lie in the old integral polynomial module. Before using them as a zero-lock lattice, intersect their acquired K-span with that fixed original module by rational kernels and HNF.

One must not iterate the coefficient operators at the same cap. A binary transfer takes a bank valid through 2B to one valid through B. k successive transfers starting with a 2^k B certificate produce B-valid equations. At a fixed weighted degree their matrices are diagonal on the original monomial coordinates. Each round increases the certified K-span to dimension at most N, so exact row reduction can retain at most N equations before the next transfer. This prices the iterated operator computation without writing a tensor product of all coefficient rows. The validity loss is still a factor 2 at every round.

The iterated substitution uses products of k two-root sums, whereas direct d=2^k transfer uses sums of d independently chosen roots. They are different certificate operations. Direct transfer requires D<2n/d and pays M_d; k binary rounds only require D<n each time and pay k rounds of the reduced coefficient computation. Rational field elimination has output height linear in its current input height times a polynomial in n,N,D; hence the conservative k-round height multiplier is (nND+2)^{O(k)}, with an absolute polynomial exponent on the original height. For polylogarithmic k this remains quasipolynomial in the stated regime. Neither operation is asserted to acquire every true short-word relation or to yield a decodable locus uniformly.

## 4. Unary three-tap consequence

Now assume n>=4, let I be a nonzero fractional R-ideal with arbitrary positive invariant metric q, and supply ONE nonzero

    P(X_1,X_3,X_5) in K[X_1,X_3,X_5], wt(P)<=D<n,

certified to vanish on every x in I with q(x)<=2B. For n=4 or other small parameters the theorem still applies whenever these degree conditions hold; in particular D<6 forces the target nonzero B-ball to be empty by the argument below.

There is a zero-error expected quantum polynomial-bit algorithm in n,D and the written input that lists the ENTIRE nonzero original B-ball. There are at most 2n floor(D/6) candidates before original filtering. Zero is handled directly. No minimum-isolation promise, field-line freeness, or finite-projection hypothesis is needed for this supplied three-tap branch.

For each nonzero x with q(x)<=B, Section 2 proves

    P(x(Z+W), sigma_3(x)(Z^3+W^3), sigma_5(x)(Z^5+W^5))=0.       (5)

The two-atom surface has the absolutely irreducible equation

    Q(X_1,X_3,X_5)=X_1^6-5X_1^3X_3-5X_3^2+9X_1X_5.

Indeed it vanishes by direct expansion. The first two moment functions Z+W and Z^3+W^3 have nonzero Jacobian determinant, so their image closure has dimension two. Q is primitive and linear in X_5 over K[X_1,X_3], hence irreducible: X_1 does not divide its constant coefficient because of the -5X_3^2 term. It therefore generates the height-one prime ideal of that image closure.

For a scale u!=0, normalize u^6 Q(X_1/u,X_3/sigma_3(u),X_5/sigma_5(u)). This is

    Q_(b,c)=X_1^6-5bX_1^3X_3-5b^2X_3^2+9cX_1X_5,
    b=u^3/sigma_3(u), c=u^5/sigma_5(u).                        (6)

Equation (5) proves that Q_(b,c), with u=x, divides P over K. Every sought word is ITSELF one of the scales of such a factor. Consequently no enumeration of all physical points on a scaled Q-surface is needed.

Distinct pairs (b,c) in (Kbar^*)^2 give distinct normalized absolutely irreducible factors of weighted degree six. In a polynomial ring with positive weights, the maximum weight of a nonzero product is the sum of the maximum weights of its factors. Unique factorization therefore bounds the number of pairs for which Q_(b,c) divides P by floor(D/6).

## 5. Acquire the factors without multivariate factorization

Write m=deg_(X_5) P. Substitute

    X_5=-(X_1^6-5bX_1^3X_3-5b^2X_3^2)/(9cX_1)

in P and multiply by (9cX_1)^m. Equate all resulting X_1,X_3 coefficients to zero, and require b*c!=0. These equations characterize Q_(b,c)|P exactly. For each fixed nonzero pair b,c over Kbar, substitution is the quotient by its linear equation after X_1 is inverted. Since Q_(b,c) is primitive irreducible and is not associated to X_1, divisibility in that localization is equivalent to divisibility in the original polynomial ring.

All parameter equations have degree O(D) in b,c, there are polynomially many, and their coefficient heights are polynomial in D and the original written height. Dense expansion is harmless here because there are only the four formal variables X_1,X_3,b,c. This is a fixed-dimensional polynomial operation, not an uncharged factorization oracle.

To acquire all pairs, write K=F(i) with F=K^+, and use one primitive real element h=zeta+zeta^(-1) for F. Replace each coefficient by a(T)+i b(T), impose the defining polynomial for T and an isolating interval selecting the intended embedding, and split b,c into real and imaginary parts. There are FIVE real variables in total. The inequations b,c!=0 become positive squared absolute values. The resulting real algebraic set is finite, with at most floor(D/6) points, by Section 4. Exact connected-component sampling gives every pair in a joint real algebraic representation.

The component-sampling and height bounds of Basu's survey, Theorem 3.6, have cost polynomial in n,D and written height at this fixed dimension. Test field membership of both parameter coordinates by rational linear algebra in each joint sample field, exactly as in Appendix A.4 of [shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md): the sampled primitive coordinate embeds F, and the real and imaginary parts must belong to its rational span. Keep only pairs b,c in K, then verify the polynomial substitution equations exactly. Non-K sample pairs cannot correspond to an actual scale x in K.

For each passing pair solve

    u^3=b sigma_3(u)                                            (7)

using the prescribed-ideal and positive-profile reconstruction in Appendix A.5 of [shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md). The operator 3-sigma_3 is invertible on every valuation/log permutation module, with inverse infinity norm at most 1/2. Original cap/denominator bounds apply because every sought scale u is an original B-word. Thus every attempted pair has a polynomial-bit bounded computation: reject out-of-range valuations/logs before large ideal powers or exponentiation, reconstruct u bar u, check ideal/norm compatibility, apply Lenstra--Silverberg, and enumerate at most 2n root phases. Verify (7), c=u^5/sigma_5(u), the entire original polynomial P, ideal membership, the original cap, nonzeroness and any requested congruence. All false pairs and phases are charged.

Every original target occurs because its pair is listed and u=x passes every check. Conversely only original cap words are returned. The at-most-2n solutions per b follow from invertibility of 3-sigma_3: the ratio of two solutions has zero valuation and zero archimedean logarithms and is therefore a root of unity.

Verified quantum integer factorization and repeated correct-or-failure calls give zero-error expected time. A fixed repetition cap instead reports failure with its charged probability. Apart from that familiar arithmetic, the three-tap procedure uses exact rational, algebraic-number and finite-dimensional polynomial operations. Numerical B enters through its binary length and the resulting polynomial-bit cap bounds.

## 6. Prior scope and the remaining coverage problem

The unpublished workspace manuscript

    research-audits/dyadic-single-row/POWER_SUM_READOUT_OF_CONJUGATE_WORDS.md

already proves the two-atom equation, full-root-grid forcing of a hidden scaled template, and recovery of a template's translation/scale. Its companion BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md already proves invertible group-ring tag recovery. The fixed-exponent arithmetic used here is reproduced and disclosed in the published [shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md) Appendix A. These inherited decoders are not new claims.

The added certificate operation is the finite-grid DENSITY transfer from a dB certificate to B-valid coefficient equations, using only guaranteed short points rather than a supplied full short grid. Its exact-cap two-atom specialization makes every B-word a hidden factor SCALE, which yields the complete three-tap candidate bound above. It does not require solving every other factor of P, because every target is assigned one of the verified Q_(b,c) factors.

A shared-Witt relation bank generally uses more than three taps. Intersect its certified K-span, or a separately priced certified ideal truncation, with K[X_1,X_3,X_5] in the written degree range. A nonzero result invokes Sections 4--5; an empty intersection is UNRESOLVED. The general coefficient transfer can also be followed by the already priced finite-coordinate projection test on its normalized locus. Neither operation is asserted to pass on every input.

Many relations may remain multiples of one equation. The d-atom coefficient matrix at fixed weight has columns product_a(Z_1^a+...+Z_d^a)^(j_a); its nullspace is a known structured relation space, but scaling its columns by unknown physical monomials does not by itself acquire a correct template translate. Repeated coefficient operations consume their cap factors as stated in Section 3. Minimum isolation does not remove these quantitative acquisition and coverage obligations.

The three-tap supply requirement already fails on an easy positive input, so it cannot be silently appended to the theorem. For dyadic n>=8 take I=(1-zeta)R with coefficient metric and B=2. Its minimum is two. Every sum of four roots pairwise distinct up to sign belongs to I and has energy four. A three-tap P of weight D<n vanishing through 2B=4 would vanish after substitution by the four-atom moment map. Fixing the other three roots leaves at least 2n-6>D admissible choices for each unfixed variable, so repeated univariate interpolation on this punctured grid forces the substituted polynomial to be identically zero. But the four-atom map to taps 1,3,5 is dominant: a three-column Jacobian minor is a nonzero multiple of the Vandermonde in the corresponding squared atoms. Thus P=0. The original minimum-shell two-atom decoder still solves this source; this observation only excludes a uniform supply guarantee for this particular twice-cap three-tap shortcut.

References used for the inherited exact arithmetic:

- [Basu, Algorithms in Real Algebraic Geometry: A Survey, Theorem 3.6](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf).
- [Lenstra--Silverberg, Testing Isomorphism of Lattices over CM-Orders, Theorem 1.3](https://arxiv.org/pdf/1706.07373).
- Published [shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md), Appendix A.4--A.5, including its precise unbundled binomial-manuscript disclosure. The two workspace manuscripts above are unpublished antecedents; the needed geometry and arithmetic are reproduced here and in that published appendix, rather than imported as additional unbundled proof dependencies.

## Appendix A. Power-sum transporters and a linear readout certificate


### A.1. Exact input and the acquired linear space

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=O_K, and sigma_a(zeta)=zeta^a for odd positive a. Let I be a nonzero fractional R-ideal with positive invariant rational energy q(x)=av_K(alpha x bar(x)), alpha totally positive in K^+. The target is the nonzero original ball x in I, q(x)<=B, for rational B>=0. Zero is handled directly, and B=0 has no nonzero targets. Extra requested congruences may be imposed by exact final filtering.

Fix an atom count s>=1, h=2^ceil(log_2 s) (h=1 for s=1), and 1<=w<=D<2n/h. Supply a K-linear space U of polynomials homogeneous of tap weight w, all certified to vanish on the ENTIRE original sB-ball. This whole-ball condition is used by multiplier transfer; a guarantee confined to an arbitrary residue class is not substituted for it.

Use the written full monomial dictionary

    M_w={mu=(mu_a): a odd, 1<=a<=D, sum_a a mu_a=w},
    N=|M_w|, X^mu=product_a X_a^mu_a.

An acquired smaller dictionary can be padded by zeros. Let e index the pure monomial X_1^w. Write a basis of U as columns of an N-by-r matrix U_mat over K. For each mu form

    P_mu(Z)=product_a (Z_1^a+...+Z_s^a)^mu_a.

Let B_s be the EXACT integer coefficient matrix whose mu-th column is P_mu in the ordinary degree-w monomials in Z_1,...,Z_s. Acquire

    K_s=ker_K B_s,
    T={z in K^N: B_s diag(z) U_mat=0}.                         (A1)

T is a K-LINEAR space, obtained by field elimination on these displayed equations. It is not a nonlinear transporter-oracle input.

The finite-multiplier-grid lemma proves that every nonzero target x gives

    z(x)_mu=product_a sigma_a(x)^mu_a in T cap (K^*)^N.        (A2)

Indeed, take the first s columns of an h-by-h Sylvester sign matrix. Orthogonality gives total row energy h s q(x)<=h s B, so some row has energy <=sB. Each row's sign change permutes the root grid mu_(2n)^s, so at least a 1/h fraction of all root tuples give original multiplier words through sB. The specialization f((sigma_a x)sum_i Z_i^a) has total degree w<=D and vanishes on this fraction. The product-grid root bound for a nonzero polynomial is w/(2n)<1/h, so the specialization is identically zero. Its coefficient equations are exactly (A2). No short multiplier, original word or diagonal transporter was sampled.

### A.2. The direct proportional-coordinate gate

Acquire a basis matrix V of T. Its mu-th row is the coordinate functional l_mu:T->K. If ANY row is zero, (A2) certifies that the nonzero original B-ball is empty. This conclusion relies on the supplied relation certification, as does the construction itself.

Otherwise test each mu!=e for proportional nonzero row functionals

    l_e=b l_mu, b in K^*.                                    (A3)

Obtain b from one nonzero entry of l_mu and verify every column of V. All successful and failed tests are exact field linear algebra. A passing pair gives, for every nonzero original target,

    x^(w-mu_1)=b product_(a>1) sigma_a(x)^mu_a.                (A4)

Set

    A_mu=(w-mu_1)Id - sum_(a>1) mu_a sigma_a,
    delta=w-sum_a mu_a=sum_(a>1)(a-1)mu_a >=2.                (A5)

The last inequality holds because mu is not pure and every other tap is odd and at least three. On every permutation module A_mu has an inverse of infinity norm <=1/delta, by its geometric-series expansion after division by w-mu_1. This applies to the regular representation, all finite-prime orbit modules, and the archimedean permutation module.

Appendix A.4 lists every original solution of (A4), with at most 2n candidates before original filtering and polynomial written bit cost even at arbitrary binary B. If no test passes, report UNRESOLVED; no emptiness or capture inference follows. One passing pair covers the entire target ball, and exact original filters remove extraneous solutions.

This direct gate is precisely generic binomial search after coefficient transfer. If C is the row span of the stacked matrices B_s diag(u), with u running through the basis columns of U_mat, then T is its dot-product annihilator. Equation (A3) holds exactly when the two-coordinate vector e_e-b e_mu belongs to C. The new structural statement below is a rank/matroid condition guaranteeing that such a binomial exists, rather than a different arithmetic solver.

### A.3. Full kernel coverage and circuits force the gate

The following sufficient condition is entirely checkable:

    dim_K U = dim_K K_s,
    (B_s)_e is in the span of the other columns of B_s.         (A6)

The second test is rank(B_s with column e deleted)=rank(B_s). It supplies a minimal circuit containing e: choose independent other columns spanning the pure column; its unique representation, after discarding zero coefficients, gives a circuit C with a unique dependence nonzero on every entry.

Under (A6), the algorithm either excludes every nonzero target by a zero row of V or passes (A3), and therefore lists the complete original B-ball.

For the unconditional linear-algebra guarantee, assume no coordinate functional on T is zero. Finitely many proper coordinate hyperplanes cannot cover T over the infinite field K. Hence T contains a point z0 with every coordinate nonzero. This follows from the row tests; no acquisition or physical interpretation of z0 is needed. Equation (A1) and the dimension equality give diag(z0)U=K_s.

For every z in T, diag(z/z0) preserves K_s; zero entries of z are allowed. A diagonal endomorphism preserving a matrix nullspace is constant on each component of its column matroid. To see this, a minimal circuit C has a one-dimensional supported nullspace, whose nonzero relation uses every circuit entry. The preserving diagonal map sends that relation to a relation supported in C, so it is a scalar multiple and the diagonal entries are equal on C. Overlapping circuits give equality on components. Conversely, circuit relations span the nullspace, so componentwise-constant diagonals preserve it.

For the acquired circuit touching e, choose mu in C other than e. Every z in T satisfies z_e/(z0)_e=z_mu/(z0)_mu. Thus the two nonzero coordinate functionals are proportional, and the algorithm obtains their ratio directly from V. This proves (A6) without acquiring a formal or physical torus point.

If dim U>dim K_s, (A2) is impossible, since a nonzero diagonal preserves dimension; the target ball is empty. If dim U<dim K_s, the direct gate in Appendix A.2 still applies. A single supplied relation whose nonzero columns in B_s form a circuit touching the pure column already forces the corresponding proportionality; unrelated coordinates may remain free. Full-kernel coverage is sufficient, not necessary.

The same certificate works on any written subset S of the monomial dictionary containing e: replace U by U cap K^S and B_s by its column restriction. Enumerating subsets of size <=k costs N^{O(k)} times the charged linear-algebra work, which is quasipolynomial when k and log N are polylogarithmic. This is an optional sparse certificate, not extra coverage beyond the full direct test: every subset-transfer span lies in the full transferred span, so its binomial was already present in C. No random-sampling or hit-probability claim is made.

There is no untested staircase-existence premise in (A6). The pure-column circuit condition is acquired directly from B_s. It is sufficient for the proof regardless of how its circuit arose.

For a concrete passing example, take n>=8, I=R with coefficient metric q_0(x)=av_K(x bar(x)), B=1, s=2 and w=D=6. Every word of energy <=2 is a sum of at most two signed power-basis roots. Hence U=span{Q2}, with Q2=X_1^6-5X_1^3X_3-5X_3^2+9X_1X_5, is certified on the entire 2B-ball. Its four monomials are the entire weight-six dictionary. The first three specialized columns are independent because Z+W and Z^3+W^3 are algebraically independent, so ker B_2 is the one-dimensional all-nonzero circuit generated by Q2. Equation (A1) forces T to be the constant-coordinate line; (A3) gives x^3=sigma_3(x). Appendix A.4 returns exactly the root-of-unity orbit. The original Q2 locus is positive-dimensional, so this illustrates successful additional coefficient transfer. The source was already easy by prior methods; no new algorithmic coverage is claimed.

### A.4. Dominant-binomial arithmetic, including false calls

This extends the explicitly reproduced fixed 3-sigma_3 readout in published [shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md), Appendix A.5, to (A5). The reduction is given here rather than imported as a new unbundled manuscript dependency.

Choose an integer M>=1 clearing I, and a power of two H>=1 bounding every |sigma(x)| for an original B-word. A certified upper bound on sqrt(nB/min_sigma sigma(alpha)) suffices. Both have polynomial binary height in the written input and binary B. Put V0=ceil(n log_2(MH)). Every finite valuation of nonzero Mx is in [0,V0], since its nonzero integer absolute norm is at most (MH)^n. Every archimedean log lies in

    [-n log M-(n-1)log H, log H].                              (A7)

Factor the numerator/denominator ideals of (b), including primes dividing M. Verified quantum integer factorization, polynomial finite-field factorization at odd primes, and the explicit unique dyadic prime supply these ideals. On each prime orbit solve A_mu v(x)=v(b) exactly. Equation (A5) guarantees invertibility; its geometric-series inverse has nonnegative entries and row sums 1/delta. All other valuations vanish. Reject noninteger valuations or valuations of Mx outside [0,V0] BEFORE constructing ideal powers. Retained candidate ideals J=(x) have polynomial written height. No actual target is rejected.

At archimedean embeddings solve the analogous system from log|sigma(b)|. The inverse bound <=1/2 controls error amplification. Approximate logs, reject values certified more than 1/2 outside (A7), then exponentiate. Polynomially many precision bits suffice: on the retained interval the derivative of exp(2t) is at most 2 exp(2) H^2, and M^2 x bar(x) is integral. Inverse cyclotomic Fourier interpolation with coefficient error <1/4, followed by integer rounding, gives the unique possible h=x bar(x). False calls also have polynomial-size intermediates; retaining a value near the rejection boundary is harmless.

Reject unless h is real and totally positive and J bar(J)=(h). Lenstra--Silverberg's prescribed-generator theorem produces x0 with J=(x0), x0 bar(x0)=h, or rejects. Clear an ideal denominator and scale h by its square for an integral interface. Every other such generator differs by one of the 2n roots of unity, since its ratio is an integral unit of absolute value one at every embedding.

Check (A4) EXACTLY on each root phase, then I-membership, q(x)<=B, nonzeroness, requested congruences and all other original filters. The total exponent size in (A4) is <=2D, so these final exact field powers have polynomial cost and height in D and candidate bit size. Completeness follows because every target survives valuation, norm and phase recovery; soundness is by the exact final checks. Independently, the ratio of two solutions of (A4) has zero finite valuations and archimedean logs by invertibility, hence is a root of unity. This proves the at-most-2n bound.

Verified factorization and repeated correct-or-failure calls give zero-error expected quantum polynomial time. A fixed charged repetition budget may instead report failure with its stated probability. A failed probabilistic attempt is never used as an absence certificate.

### A.5. Written dimensions, heights and composition

B_s has N columns and at most R_s=binom(w+s-1,s-1) rows (R_1=1). Repeated sparse multiplication constructs it; entries are nonnegative integers <=s^w, of bit length O(D log(s+1)). Its coefficient-operation cost is polynomial in N,R_s,D,s. These written dimensions are charged, rather than replaced by a compact circuit assertion.

The equations for T have at most r R_s rows and N columns. Field arithmetic, kernels, circuit extraction and every proportionality trial cost polynomial time in n,N,R_s,D,s and written height. Determinant bounds give output heights linear in input height times a polynomial in these structural dimensions. Appendix A.4 adds polynomial time in n,D, binary B and these heights, apart from the stated quantum factorization and prescribed-generator operations. All failed row/rank/proportionality tests, false arithmetic proposals and root phases are charged.

The total cost is quasipolynomial when D,s and log N are polylogarithmic in n and the relation bank has its charged written size. It fits D comparable to (log log n)^2 and N=exp(O(sqrt D)). All exponents on the original input bit height are absolute constants.

One can test every available weight w. Rotation stability of the origin-centered whole ball and D<2n permit exact weight splitting; the weight-w component retains sB certification. One successful weight lists the whole target ball. A further s-atom transfer would consume a further cap factor; this construction does not authorize uncharged iteration at the same cap.

### A.6. Prior comparison and remaining quantitative target

[Zero-lock](ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md) and [sparse-dictionary](SPARSE_TENSOR_DICTIONARY_ACQUISITION.md) priors acquire certified spans and actual Schur quotients. Published [shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md) acquires a nonzero relation at a growing cap, and its Appendix A prices a finite normalized-coordinate projection test. Here a linear transporter forces a dominant binomial without requiring the full normalized locus or its z3 projection to be finite. The direct gate is equivalent to existing two-coordinate search after transfer; the new rank/matroid criterion proves when that search succeeds or excludes nonzero targets.

The multiplier-density step (A2) is proved in Sections 1--2 above. Appendix A.4 explicitly extends the published shared-Witt Appendix A.5 with the same original-cap and false-call bounds. The prescribed-generator input is [Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373).

Nothing forces (A3) or (A6) on every shared-Witt input. A relation vanishing on all s-atom multiples need not fill the entire known s-atom kernel. Counting low-slope vectors without excluding multiples does not supply that equality. The remaining target is a quantitative actual-quotient or Hilbert-function argument forcing a tested proportionality or another priced component condition.

Two global gaps remain distinct. The growing Witt radius need not reach an arbitrary input's minimum-to-determinant ratio. Even when the required cap is reached, neither three-tap intersection nor the transporter rank/proportionality gate is proved to pass uniformly. The finite-grid transfer and complete readouts do not by themselves solve unrestricted global exact SVP.

Review record: all four full final combined-source reviews through (7)/(A7), Sections 1--6 and Appendix A, PASS with no corrections. The final header/footer update records review status only; mathematical body and citations are unchanged.
