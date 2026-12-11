# Weighted odd-Witt banks and complete growing-radius affine balls

Alexander Kolpakov — Advent 2026

Analytical composition, 11 December 2026. The shared odd-Witt interpolation theorem supplies an equation on every original affine ideal ball in its stated growing range. The later singular mixed-conjugate reader supplies the missing original readout. The point needed for growing parameters is that its Hasse computation stays in the actual downward-closed weighted bank, rather than a full total-degree simplex.

## 1. The quantitative conclusion

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and let \(I\) be any nonzero fractional ideal with original metric
\[
 q(x)=\operatorname{av}_K(\alpha x\overline{x}),\qquad
 g(I)=(NI)^{2/n}\operatorname{GM}_K(\alpha),
 \tag{1}
\]
where \(\alpha\in K^+\) is totally positive. The target \(v\in K\) and a rational cap \(B\ge0\) are written inputs. The original weight can be arbitrarily uneven and have arbitrary binary height.

For every fixed rational \(\varepsilon>0\), there is an input-independent computable nondecreasing rational cutoff \(R_\varepsilon(n)\) tending to infinity, with
\[
 R_\varepsilon(n)
   =\Theta_\varepsilon\!\left(
       \sqrt{\log\log n}\,(\log\log\log n)^2\right)
 \quad(n\longrightarrow\infty),
 \tag{2}
\]
and a single bounded-error quantum algorithm listing ALL words in
\[
                \{x\in I:q(x-v)\le B\},
                 \qquad B\le R_\varepsilon(n)g(I),
 \tag{3}
\]
including every boundary tie, in
\[
             2^{\,O_\varepsilon((\log(2n))^{2+\varepsilon})}
                      \operatorname{poly}(\beta).
 \tag{4}
\]
The exponent on the original input length \(\beta\) is absolute. The cutoff is explicitly constructed below; no asymptotic formula is used for an algorithmic boundary test.

This gives complete shortest-word recovery on every unary input whose normalized minimum is at most \(R_\varepsilon(n)\), by choosing the least nonzero returned word in the homogeneous ball. It does not cover general normalized minima of order \(n\), and (4) is not claimed to be \(2^{O(\log^2 n)}\).

## 2. The acquired weighted equation and its exact cap

For an integer \(D\) with \(1\le D<2n\), give the variable \(X_u\) weight \(u\) for each positive odd \(u\le D\). Let
\[
 \mathcal A_D=
 \{\gamma\in\mathbb Z_{\ge0}^{\{u\ {\rm odd}:u\le D\}}:
                      \sum_u u\gamma_u\le D\},\qquad
                 \nu=|\mathcal A_D|.
 \tag{5}
\]
This set is downward closed coordinatewise, contains the constant, and has ordinary total degree at most \(D\). Its labels are distinct automorphisms of \(K\).

We use the following complete formation contract from the published *Shared odd-Witt interpolation* proof, Sections 1–5. It acquires an actual projective coefficient module of native rank \(\nu\), on precisely the monomials (5), and a rational positive Gaussian Gram. For a computable rational \(c_D>0\), every ball with \(B\le c_Dg(I)\) admits a nonzero first-term equation
\[
                P((\sigma_u x)_u)=0
                  \quad\text{for every }x\in I,\ q(x-v)\le B.
 \tag{6}
\]
The equation is acquired from the input; it is not supplied with a winning word or a finite-shell value oracle. Its support remains in (5).

Here is the exact cutoff from that contract. Put
\[
 A=\nu^{-1}\sum_{\gamma\in\mathcal A_D}|\gamma|,\quad
 t=\frac{D}{D+A},\quad
 S_D(t)=\sum_{u\ {\rm odd}\le D}t^u,
\]
\[
 P_0=\prod_{\gamma\in\mathcal A_D}\prod_u u^{\gamma_u},
 \quad J_0=\prod_{\gamma\in\mathcal A_D}\prod_u\gamma_u!,
 \quad T=\nu A,\quad
 H_0=\left(P_0^2t^{D\nu}/J_0\right)^{1/T}.
 \tag{7}
\]
Take \(h_0\) to be the largest dyadic power at most \(H_0\), using exact rational power comparisons, and set
\[
                         c_D=\frac{A h_0}{4S_D(t)}.
 \tag{8}
\]
Then \(H_0/2<h_0\le H_0\). This deterministic choice fixes \(c_D\) once \(D\) is fixed. All its written heights and comparison work are polynomial in \(\nu,D\). With \(\rho=B S_D(t)/A\), the acquired module's squared determinant scale times every protected squared evaluation norm is at most \((\mathrm e/4)^A<1\). Hence (6) is valid with fixed strict slack, including equality in the rational cap test. The zero cap is an exact membership test of \(v\).

The same predecessor proves
\[
            c_D=\Theta(D^{1/4}(\log D)^2),\qquad
             \nu\le e^{3m}\quad\text{when }D=m^2.
 \tag{9}
\]
Its module and Gram heights are polynomial in \(n,\nu,D,\beta\), with an absolute exponent on \(\beta\). The uniform quantum filtration clock is
\[
 \exp\!\left(O((\nu+1)^4\log^2(2n)+(\nu+1)^8)\right)
                          \operatorname{poly}(\beta_{\rm aux}).
 \tag{10}
\]
The sampler's recognized failure and confidence amplification are part of this contract. No growing-rank call is treated as a fixed-rank call.

The particular arithmetic module, Witt-coordinate determinant, Gaussian evaluation estimate, rational cutoff and partition asymptotic are the predecessor's results. We do not replace them by an unproved claim about a full finite-target value lattice.

## 3. A uniform downward-closed Hasse reader

We now make the parameter dependence of the singular mixed-conjugate reader explicit. Suppose a finite coordinatewise downward-closed bank \(\mathcal A\) has \(\nu\) monomials, maximum total degree \(d\ge1\), and automorphism labels at most \(U\). Give an explicit formally nonconstant polynomial supported there, integral at the dyadic prime after normalization. Put \(N=na\), where \(a\ge1\) is the requested binary precision.

Normalize by the common dyadic content of the nonconstant coefficients; a resulting nonintegral constant proves that there is no integral root. The reader need only cover exact integral roots, or reductions of integral points satisfying the normalized congruence through precision \(dN+n\). It does not enumerate every shallow congruence root at precision \(N\).

Every coordinate translation, coordinate scaling, and Hasse derivative of a polynomial supported in \(\mathcal A\) stays in \(\mathcal A\). Therefore replace the full simplex count in the existing proof by
\[
                            C_*=(\nu+3)d.
 \tag{11}
\]
There are at most \(\nu\) degree-\(q\) coefficients in each valuation-band argument. The selected Hasse index is obtained from an actually present monomial by removing one set binary bit from an exponent. It belongs to \(\mathcal A\). Thus trying all indices in \(\mathcal A\) and all \(2^e\le d\) contains the successful derivative, with at most
\[
                         \nu(1+\lfloor\log_2d\rfloor)
 \tag{12}
\]
trials per node. No missing total-degree-simplex monomial is needed.

All other details of the proved singular reader remain unchanged. Its capped degree-valuation profiles number at most
\[
                         (dN+n+2)^d.
 \tag{13}
\]
The lines \(v_i+ij\) have at most \(d(d-1)/2+2\) relevant breakpoints including \(0,N\). One-bit steps within distance \(2C_*\) contribute \(O(C_*(d+1)^2)\) starts. Steps capped by \(\lfloor n/C_*\rfloor\) contribute \(O(C_*(1+a))\). On each side of a midpoint between breakpoints, distance-limited steps change the distance geometrically by a factor bounded away from one by a constant times \(1/C_*\). Thus, with an absolute constant, the schedule length is
\[
           H=O\!\left(C_*(d+1)^2
                         (a+\log(2na))\right).
 \tag{14}
\]
This is a uniform bound, not an unspecified constant depending on \(d\) or \(\nu\). If \(n<2C_*\), direct enumeration of \(O/2^aO\) has logarithmic cost \(na<2C_*a\), within the same eventual bound.

For clarity, the Hasse step itself still uses the existing exact argument. At a dominant degree, take the initial coefficient-valuation band with consecutive gaps less than \(ds\). Its valuations are at most \(\nu ds\). Maximal binary popcount within that band produces a derivative whose odd surviving terms are pure \(2^e\)-powers. Even binomial multipliers gain \(n\), and the other coefficients retain an additional \(ds\) after normalization. The choice (11) leaves all required margins. Translation then gives an affine pure-power equation in characteristic two at precision \(2^e s\le n\). Its Frobenius root extraction from \(O/\pi^{2^e s}\) back to \(O/\pi^s\) is injective and exact.

At these block precisions the normalized linear congruence has at most \(n^{4U}\) solutions. Indeed the finite cyclic-algebra proof uses at most \(2U\) horizontal generators, and the \(\sigma_5\)-fixed group modulo \(2O\) has size \(n^2\). The trivial ambient bound covers \(n\le2U\). Hence a uniform branching bound is
\[
              B_*=2+\nu(1+\lfloor\log_2d\rfloor)n^{4U}.
 \tag{15}
\]
Both unsuccessful affine solves and all derivative trials are charged. The complete tree, summed over profiles, has logarithmic size at most
\[
 O\!\left(
 d\log(dna+n+2)+
 C_*(d+1)^2(a+\log(2na))
       [U\log(2n)+\log(\nu(d+1))]
 \right).
 \tag{16}
\]
The same bound, times a polynomial in all written dimensions and heights, pays its classical formation and output. Translations can be expanded by pairs of exponent vectors in the downward-closed bank, at most \(\nu^2\) pairs per slot pattern; their binomial factors and powers have logarithmic heights polynomial in \(n,\nu,d,a\) and the current equation height. The original equation is reused at every prefix. Thus (16) does not hide a height exponent that grows with \(d,\nu\), or the depth.

For the odd-Witt bank, take \(d,U\le D\) and \(\nu=|\mathcal A_D|\). If \(a=O(\log(2D))\) and \(\nu,D\) are polylogarithmic in \(n\), (16) is
\[
                       O((\nu+3)(D+1)^4\log^2(2n)).
 \tag{17}
\]
This is the quantitative improvement over using the dense total-degree count \(\binom{k+D}{D}\). It is a support-preservation calculation within the existing proved reader.

## 4. From all local roots to every original affine-ball word

Let \(P\) be the equation (6). If it is a nonzero constant, the protected ball is empty. Otherwise choose an element \(c\) of a written ordinary basis of \(I\) having least dyadic valuation. Then
\[
                              IO=cO.
 \tag{18}
\]
The choice and valuation are acquired by exact ideal membership or local normal forms, with polynomial written height; a fractional ideal can first have one rational denominator cleared.

Replace each variable \(X_u\) by \(\sigma_u(c)Y_u\). This preserves the monomial support and formal nonconstancy. Clear the written denominators and divide by the common dyadic content of the nonconstant coefficients. A nonintegral constant again certifies emptiness of the local integral fiber. For every original \(x\in I\), the local quotient \(y=x/c\) belongs to \(O\), and a protected point is an exact root of the normalized equation. No Archimedean bound on \(y\) is used.

Choose the least integer \(a\ge1\) with
\[
                              4^a>8c_D.
 \tag{19}
\]
By (9), \(a=O(\log(2D))\), with finitely many small \(D\) absorbed in an absolute bound. The reader of Section 3 lists residues in \(O/2^aO\) containing every protected \(y\). An integral representative \(y_0\in R\) determines the ACTUAL original coset
\[
                              cy_0+2^aI.
 \tag{20}
\]
Indeed \(cR\subseteq I\), and multiplication by \(c\) is an isomorphism \(R/2^aR\to I/2^aI\): it is an isomorphism at the only prime dividing the modulus. This is not an ideal-closure approximation to an ordinary source image.

On (20), the target becomes \(v-cy_0\), the ideal is \(2^aI\), and its squared determinant scale is \(4^ag(I)\). Therefore
\[
                         \frac{B}{g(2^aI)}<\frac18.
 \tag{21}
\]
Invoke the existing complete small-radius affine unary reader, with its fixed-native-rank quantum clock. Test every returned point against the original ideal, this coset, and the closed original cap. Each coset contains at most one protected point: two such points would differ by a nonzero vector of \(2^aI\) of squared norm at most \(4B<g(2^aI)\), whereas every unary ideal vector has squared norm at least its ideal's determinant scale by AM--GM and the ideal norm. The complete reader handles empty cosets as well.

Every protected original word is recovered on its own residue, and every accepted output is an actual word in the requested ball. Deduplicate. This does not require an original score frame or an attained nonlinear label. It uses the actual ideal's local generator and the separately proved small-radius affine list. All proposed residues, including false nonlinear extensions, are paid.

The quantum completeness/failure budgets are allocated over the explicit upper bound (13)--(16), together with the equation-acquisition call. Exact membership filtering certifies positive outputs but is not used to certify that a failed list omitted nothing. Bounded repetitions and confidence amplification preserve the stated clock. No numerical scan through original energies is used.

## 5. One explicit growing schedule

Let
\[
 L=\lceil\log_2(2n)\rceil,\qquad
 \ell=\lfloor\log_2 L\rfloor,\qquad
 \varepsilon_0=\min(\varepsilon,1),\qquad
 m=\max\!\left(1,\left\lfloor\varepsilon_0\ell/60\right\rfloor\right).
 \tag{22}
\]
These are integer or rational comparisons, not transcendental boundary decisions. For each \(1\le j\le m\) with \(j^2<2n\), compute \(c_{j^2}\) by (7)--(8). Define
\[
                  R_\varepsilon(n)=
                    \max\bigl(1,\{c_{j^2}:1\le j\le m,\ j^2<2n\}\bigr).
 \tag{23}
\]
The sets of candidate degrees are nested as \(n\) grows, and each \(c_{j^2}\) is fixed by its deterministic dyadic choice, so this cutoff is nondecreasing. If the maximum is one, use the established fixed-radius-one reader. Otherwise use a degree attaining that maximum. Only \(m\) finite parameter computations are needed, all within the same bound.

For the selected degree \(D\le m^2\), the support rank satisfies
\[
                 \nu\le e^{3m}=O(L^{\varepsilon_0/10}).
 \tag{24}
\]
Here \(\log_2L<2\log L\) gives the displayed convenient exponent; the maximum with one only changes an absolute factor. The finitely many small degrees cause no new asymptotic case. They can use their fixed-radius algorithm or the direct small-\(n\) branch already charged in Section 3.

The quantum term (10) is
\[
             \exp\!\left(O_\varepsilon(L^{2+2\varepsilon_0/5}
                                      +L^{4\varepsilon_0/5})\right).
\]
The readout term (17) is
\[
          \exp\!\left(
            O_\varepsilon(L^{2+\varepsilon_0/10}
                                      (\log(2L))^8)\right).
\]
Both are bounded by (4); polynomial factors in the equation-output length merely change their absolute constants. This includes all original-height costs and all final unary calls.

Finally \(m=\Theta_\varepsilon(\log L)\), so (9) gives
\[
 c_{m^2}=\Theta_\varepsilon(\sqrt{\log L}(\log\log L)^2).
\]
Taking the finite maximum in (23) preserves this order: the same uniform asymptotic upper bound applies to all large \(j\le m\), and finitely many small \(j\) contribute a fixed maximum. This proves (2).

A slower schedule also gives a quantitative version at the peer's near-strict clock: replace \(m\) in (22) by
\[
                  m=\max(1,\lfloor\log_2\log_2(4L)/100\rfloor).
\]
Then the total clock is \(2^{O(L^2\log(2+L))}\operatorname{poly}(\beta)\), while the cutoff has order
\(\sqrt{\log\log L}\,(\log\log\log L)^2\) as \(n\) tends to infinity. The larger-radius conclusion (2)--(4) is the main statement.

## 6. Exact cap endpoints and scope

For a supplied rational \(B\), the test \(B\le R_\varepsilon(n)g(I)\) is exact by raising to the field degree: \(g(I)^n\) is a positive rational determinant. To request the entire ball at the possibly irrational endpoint, clear a common denominator \(D_0\) for all values of the original affine energy \(q(x-v)\), \(x\in I\), and set
\[
 B_0=\frac{\lfloor D_0R_\varepsilon(n)g(I)\rfloor}{D_0}.
 \tag{25}
\]
Exact rational power comparisons acquire the floor in polynomial bit time. All actual grades lie on that grid, so this preserves the closed ball and every tie. A negative supplied cap is empty; a zero cap tests \(v\in I\).

The result is unconditional on the original ideal, target and totally positive weight within the displayed numerical radius. It is not conditional on a special form of the acquired polynomial, a nonsingular occupied disk, a supplied root, or a finite projective zero set. The general singular reader is precisely what removes those earlier readout conditions. However the resulting radius grows much more slowly than \(n\); unrestricted unary SVP, higher-native-rank coverage and practical moderate-degree constants are not claimed.

## 7. Sources and independent contributions

- Published [Shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md), SHA256 2c0a9cd6f933ae42704881fac0383cfb116ec05a95377769875c236c07555eae: the actual weighted module, rational Gaussian metric, determinant/evaluation contraction, cutoff \(c_D\), partition asymptotic, and rank-explicit formation clock.
- Peer [Singular mixed-conjugate equations](../dyadic-single-row/SINGULAR_MIXED_CONJUGATE_EQUATIONS_AT_BOUNDED_ORIGINAL_SCORE_PRECISION.md), frozen SHA256 7b1e3bb02792acf3b8c33c25fcb53cc588a803ea8ee6ba484b58cda500f1f721: complete singular overprecision readout, capped valuation profiles, Hasse band extraction and exact final filters. Its unit-reader predecessor supplies the finite cyclic linear-congruence bound.
- Peer [Affine ideal balls at every fixed determinant multiple](../dyadic-single-row/QUASIPOLYNOMIAL_AFFINE_IDEAL_BALLS_AT_EVERY_FIXED_DETERMINANT_MULTIPLE.md), SHA256 4e7994057c858ba457c13ebdb79f07a1f4139cca5d42e977cfbccf5f6c41f829: actual local ideal generator, dyadic residue-coset conversion, complete small-radius original decoder and fixed-\(C\) application.
- Peer [A uniform growing affine ideal radius](../dyadic-single-row/A_UNIFORM_GROWING_AFFINE_IDEAL_RADIUS_IN_QUASIPOLYNOMIAL_TIME.md), reviewed antecedent SHA256 72ae055859d10003fe64bb5bb12c5eeb563c11a69f983284d5f838c5ffa085b9; published continuation SHA256 07727e53c109727127cd3d77177e9a02338d8f0c78db3f35b8a24b983e40c651: an independent finite-menu construction with a computable unbounded cutoff and clock \(2^{O(L^2\log L)}\operatorname{poly}(\beta)\). Its full integer-valued simplex acquisition is not needed for the weighted module already acquired here.
- The uniform filtration parameters are also stated in the pinned upstream [PartTwo](https://raw.githubusercontent.com/anthropics/formal-math/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean) and [Notions](https://raw.githubusercontent.com/anthropics/formal-math/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean), revision 487d55985d80f85f6b749248c513ec43eae38336.

The downward-closed support refinement and its quantitative composition were derived independently in this audit; the peer separately checked the same bound before this freeze. The sources above remain unchanged. The peer readers were released in checkpoint 900c3b70aa597632df5cab188ac0f6dce3f8f5db. This publication version changes source links and status only; its mathematical text is the reviewed analytical source f6f4333d526a518687b06fa324d5a8cf8819061fd7e9c63408d7309ec3e6cd7e.

The analytical derivation used no mathematical execution, numerical experiment, test/build, repository edit or Git mutation. Publication integration is recorded separately.
