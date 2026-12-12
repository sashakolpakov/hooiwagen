# Sparse homogeneous quartic-tag certificates with complete Gaussian-line readout

Analytical source note, 2026-12-09. All four full final source-copy reviews through (7), Sections 1--5, by author/Socratic peer, root, proof auditor and results auditor: PASS. Complete character-value acquisition supplies the coefficient lattice. The homogeneous kernel gives an exact cap test without a Gaussian parameter search, and every nonzero relation has a complete original Gaussian-line decoder. No uniformly passing support or global solver is asserted. No mathematical execution was used.

## 1. Actual source and sparse high-degree bank

Let K=Q(zeta_(2n)), n>=8 dyadic, O=Z[zeta], tau_0(zeta)=zeta^(-3), and W(x)=x^3 tau_0(x). Supply a fractional O-ideal I with original unary metric q(x)=av_K(alpha x bar(x)), alpha totally positive, its ordinary basis and original-word map. Put gamma=alpha^3 tau_0(alpha).

Choose a generator sigma of Gal(K/Q(i)), numerical degree d>=1, and a nonempty support A subset {0,...,d} of size p<=P. The columns are

    W(x)^a sigma(W(x))^(d-a), a in A.                    (1)

Their physical degree is4d, even when p is small. Their nonnegative Galois exponent vectors are distinct: multiplication by3+tau_0 is invertible over Q[G], since all character eigenvalues have modulus at least2, and distinct a give distinct a id+(d-a)sigma. Thus these characters are physically independent.

The reviewed nonnegative-character value-acquisition theorem acquires their COMPLETE actual O-value module and bilinear coefficient dual M_A in zero-error expected quantum time polynomial(n,p,d,beta). It includes checked random calibration, every nonunit local stratum, the global fractional-ideal patch and all failed trials. M_A has native O-rank p. Numerical d and all original ideal/metric/chart heights are charged in beta or the displayed structural parameters. No principal generator of I or dense degree4d ordinary tensor is used.

## 2. Exact homogeneous kernel and slope test

On the formal binary columns Y^a Z^(d-a) use the diagonal Hermitian metric

    ||Y^a Z^(d-a)||_eta^2
      =(4a)!(4(d-a))!/[eta(gamma)^a eta(sigma(gamma))^(d-a)].
                                                               (2)

For h=alpha x bar(x), put u=(h^3 tau_0(h))^(1/4) at the archimedean places. Weighted AM--GM gives av_K(u)<=q(x). The squared evaluation kernel on the selected support satisfies

    E_eta<=sum_(a=0)^d eta(u)^(4a) eta(sigma(u))^(4(d-a))
                                /[(4a)!(4(d-a))!]
          <=[eta(u)+eta(sigma(u))]^(4d)/(4d)!.

The second inequality is the binomial theorem with only every fourth term retained. Taking geometric means and using av(u+sigma(u))<=2q gives

    GM_eta E_eta <=(2q(x))^(4d)/(4d)!.                  (3)

Let lambda_A be the first normalized SQUARED Hermitian slope of M_A under(2). The existing semistability/evaluation lemma says that

    lambda_A (2B)^(4d)<(4d)!                            (4)

forces EVERY polynomial in the first canonical-filtration term to vanish on the entire original B-ball. The first term is acquired with the published rank-uniform quantum filtration cost. All failed bounded calls are charged, or repeat correct-or-failure calls for zero-error expected cost.

No rho optimization is needed. Inserting rho^(4d) in every norm multiplies lambda_A by rho^(4d) and divides the bound(3) by the same factor. The exponential estimate exp(2B/rho), optimized in rho, is slightly weaker. Criterion(4) is an exact algebraic comparison: if the first term has rank r, then lambda_A^(nr) is positive rational in the normalized covolume convention; raise both sides to nr. Factorial and exponent heights are polynomial in numerical d,n,p and original bits. Equality does not pass.

## 3. Every nonzero relation has a complete original-line decoder

Choose any nonzero first-term polynomial F(Y,Z), homogeneous of degree d. The univariate F(1,T) is nonzero. Factor it over K, retaining its at most d nonzero roots t. A zero root cannot equal sigma(W(x))/W(x) for nonzero x; it can be discarded. A constant F(1,T) has no such roots.

For each retained t use the existing deterministic exact fractional-tag inverse to list every delta in K with

    W(delta)=t.                                        (5)

There are at most2n answers, and false t are rejected in polynomial written-bit time. For each delta compute the rational kernel L_delta of sigma(x)=delta x. Every nonzero kernel is one Q(i)-line: ratios of its nonzero solutions are fixed by the chosen generator sigma. Zero kernels discard inconsistent cocycles without further assumptions.

The nonzero physical zero locus of F is covered EXACTLY by these lines. If F(W(x),sigma(W(x)))=0, then t=sigma(W(x))/W(x) is listed, delta=sigma(x)/x satisfies(5), and x lies in its kernel. Conversely every nonzero kernel point has that same tag ratio and is a zero of F. There are at most2nd proposed lines; duplicates are removed by exact rational span comparison.

Intersect each retained line with the ORIGINAL I, restrict the original metric, and retain the original-word map. Each intersection has ordinary rank2. Exact two-dimensional SVP supplies its minimum; for a congruence-restricted affine intersection, use ordinary dimension2 CVP to zero when its coset does not contain zero, and SVP when it does. The requested-class optimization contract remains separate from global search. All intersections, empty tests, rejected roots and lattice calls have polynomial written-bit cost in n,d and the coefficient/source height.

If(4) passed at B, these lines cover every nonzero original B-word. Completed line optimization therefore either gives a GLOBAL original minimum when some word lies through B, or certifies the nonzero original B-ball empty. Unfinished arithmetic calls never certify emptiness. This is minimum/decision readout, not a complete list of an arbitrary binary-radius ball.

## 4. A self-certifying mode without an input cap

One may first acquire lambda_A and F, then decode and optimize all of its lines without claiming that they cover any original cap. If no nonzero kernel survives, this mode reports no certificate. Otherwise let q_* be the least returned original squared norm. It is an exact rational number and an actual original word has that norm.

If

    lambda_A (2q_*)^(4d)<(4d)!,                         (6)

then q_* is a GLOBAL original minimum. Indeed every original word of energy at most q_* must vanish under F by(3) and semistability; every smaller word would occur on one of the optimized lines, contradicting the definition of q_*. Failure of(6) leaves only a verified original incumbent and failure of this certificate. No unknown-minimum guess, cap scan, or numerical search through B is hidden in this mode.

## 5. Exhaustive sparse search and remaining adequacy

For a fixed d, enumerate every support of at most P among d+1 columns. There are at most(d+2)^P choices. Optionally enumerate all generators sigma of Gal(K/Q(i)), at most n choices. The character acquisition is repeated with its actual source and exact column map; this does not require dense native-rank d+1 filtration.

The conservative total cost for acquisition, filtration and either readout mode is

    (d+2)^P exp(O((P+1)^4 log^2(2n)+(P+1)^8))
                      poly(n,d,beta),                  (7)

with an absolute exponent on ORIGINAL beta. Factorization of F(1,T), all d roots, their at most2n inverse candidates, and every two-dimensional original optimization are included. It is quasipolynomial when P is polylogarithmic and d is at most quasipolynomial in n. Numerical d is never replaced by log d in output heights or root counts.

For fixed d the exact implicit certified cap is ((4d)!/lambda_A)^(1/(4d))/2. Comparing first slopes therefore compares these caps. Completing all support searches acquires the best such sparse label, or checks every self-certifying branch. A failed portfolio excludes only these declared tests, not all short words or all possible equations. All correct-or-failure calls must finish before that portfolio conclusion is returned.

The positive change is that high numerical degree and small native rank are now simultaneously priced, and every binary homogeneous relation has a complete Gaussian-line decoder. Uniform adequacy remains unproved: no theorem here forces a selected support's slope to pass at an original minimum. The low-degree quartic ceiling cannot be applied with support size P in place of maximum exponent d. Conversely the availability of large d does not itself prove a growing radius. Deterministic isolation of a Hermitian profile does not establish a quasipolynomial bound on its distinct quartic-tag root orbits.

Dependencies: the companion [NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md](NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md) for exact arithmetic; published [ROTATION_INVARIANT_QUARTIC_TAG.md](../../ROTATION_INVARIANT_QUARTIC_TAG.md) for all-value inversion; the uniform filtration/evaluation contract in [SHARED_ODD_WITT_INTERPOLATION.md](SHARED_ODD_WITT_INTERPOLATION.md); and the actual-line intersection contracts in [SMALL_TAP_BINOMIAL_LINE_COVERS.md](SMALL_TAP_BINOMIAL_LINE_COVERS.md). Equations(2)--(6) and their scope are proved here. All four full final source-copy reviews: PASS; this is not a new global exact-SVP claim.
