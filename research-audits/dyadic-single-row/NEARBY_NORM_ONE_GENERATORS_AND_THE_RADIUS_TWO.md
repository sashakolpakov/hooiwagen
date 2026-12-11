# A short phase near the input ideal gives every fixed radius below two

Alexander Kolpakov

Let \(I\) be any nonzero fractional ideal in \(K=\mathbb Q(\zeta_{2n})\), with dyadic degree \(n\ge2\), and let \(G\) be its positive invariant physical Gram. Write \(g=(\det G)^{1/n}\) and \(U=I/\bar I\). The input can also be the Gram and its unary marking. For \(\theta\bar\theta=1\) put
\[
       R_U(\theta)=\exp\!\left(\frac1n
       \sum_{\mathfrak P}|v_{\mathfrak P}(\theta)-v_{\mathfrak P}(U)|
                                    \log N\mathfrak P\right).
\]
Fix any rational \(1<C<2\). There is an input-only test and algorithm with bounded-error quantum cost \(2^{O_C(\log^2(2n))}\operatorname{poly}(\beta)\). If there is a norm-one \(\theta_0\) with \(R_U(\theta_0)\le1039/1000\), it lists the entire nonzero ball through \(Cg\). In particular it returns a shortest vector whenever the minimum is in that ball. It can also detect failure of this sufficient center condition. The conclusion applies to ideals for which \(U\) has no norm-one generator, as the example below shows.

## Separation and the two branches

The first mixed conductor split of a nonroot \(\psi\) writes it as \(u+\zeta v\) after discarding pure root factors. Set \(A=u\bar u\). The even component of \(\psi\bar\psi=1\) gives \(1-A=v\bar v\), so both values are totally positive. For \(D=N\operatorname{den}(\psi)\) and \(J\) its denominator ideal contracted to the half field, \(NJ\le D\) and \(Ju,Jv\) are integral. Thus \((J\bar J)A\) is integral. The dyadic prime is fixed by conjugation, so \(\psi\) is a unit there and \(A\ne1/2\). At pure splits \(D^{1/n}\) is unchanged. The Gaussian split uses the same argument over \(\mathbb Q\). The original polynomial gives \(R_R(\psi)=D^{2/n}\ge5^{1/4}\); the certificate below strengthens this to \(R_R(\psi)>153/100\). [First phase gap and exact-center recognition](NORM_ONE_PHASE_GAP_AND_REAL_DESCENT.md#the-universal-norm-one-gap)

Apply the existing phase-list algorithm at \(L=1039/1000<\sqrt2\) and take any actual returned \(\theta_0\). Use \(T=184/125\). For any phase \(\theta\) with \(R_U(\theta)\le T\), the valuation triangle inequality gives
\[
    R_R(\theta/\theta_0)\le TL<153/100.
\]
Thus \(\theta/\theta_0\) is a root of unity. All \(2n\) rotations can be tested. For every input word with \(t=\operatorname{GM}(\alpha w\bar w)/g\le T\) this finds its real line, because \(R_U(w/\bar w)\le t\). The real-circle algorithm recovers every word in the physical cap on each returned line for fixed \(C<2\). If \(U\) itself has a norm-one generator, the prescribed-generator algorithm supplies a center with \(R_U=1\) directly. [Input phase list](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md) · [Real-line descent](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#real-binary-forms-in-the-inherited-metric)

For \(t>T\), the scalar trace bound with exponent parameter \(u=1\) is strict for \(C<\sqrt{\mathrm e T}\). Indeed \(T\sum_{j=0}^6 1/j!>4\). The prescribed-value decoder lists all corresponding physical words since \(t\le C<2\). This proves the full-ball claim with the same bit and amplification accounting as the two-branch theorem. The constants depend on the gap between \(C\) and two. The near-center argument does not provide a uniform call at the endpoint. On typical classes the best center has \(R_U\ge\sqrt n\,e^{-O(1)}\), so acquiring a phase within \(1039/1000\) is a substantive input condition. [Scalar test and completion](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#combining-the-two-branches) · [Lower bound on all possible centers](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md#exact-relation-to-the-determinant-of-the-real-line)

There is also a direct lattice interpretation of the center test. For a phase \(\eta\) put \(J_\eta=I+\eta\bar I\). This is the least overideal of \(I\) stable under \(x\mapsto\eta\bar x\), and
\[
       [J_\eta:I]=\exp(H_U(\eta)/2)=R_U(\eta)^{n/2}.
\]
Indeed the sum takes the smaller valuation at each prime, and the positive and negative differences between \(I\) and \(\eta\bar I\) have equal log norm. A scalar change of coordinates \(I\mapsto zI\) multiplies both \(U\) and the center phase by \(z/\bar z\), preserving the measured distance. A second input test uses approximate invariance at the half-field steps; it can succeed even for an ideal with no such close center. [Descent using nearly invariant centers](HALF_FIELD_PHASES_AT_NEARLY_INVARIANT_CENTERS.md)

## An explicit separation constant above 1.53

For the same mixed split let \(t=A(1-A)\) and use the integer polynomial in \(A\)
\[
 F_1(A)=t^{53}(1-4t)^{10}(1-5t)^9(1-11t+29t^2)^4 .
\]
Its degree is \(160\). The factor \(1-4t\) vanishes only at \(A=1/2\). The condition \(1-5t=0\) would give \((2A-1)^2=1/5\), and \(1-11t+29t^2=0\) would give \((58t-11)^2=5\). Both are impossible since \(\mathbb Q(\sqrt5)\), ramified at five, is not contained in a dyadic cyclotomic field. Thus \(F_1(A)\ne0\), and the same norm calculation as above gives \(D^{-320}\le|N F_1(A)|\).

Here is an exhaustive integer certificate of \(\sup_{0\le A\le1}|F_1(A)|<(100/153)^{320}\). It partitions \(0\le t\le1/4\) into 4096 closed intervals. The quadratic factor takes its extremum at an endpoint or at its vertex \(11/58\), where its value is \(-5/116\).

```python
M = 16384
def numerator(j):
    return M*M - 11*j*M + 29*j*j

bound = 0
for j in range(M // 4):
    quad = max(abs(numerator(j)), abs(numerator(j + 1)))
    if 58*j <= 11*M <= 58*(j + 1):
        quad = max(quad, (5*M*M + 115) // 116)
    linear = max(abs(M - 5*j), abs(M - 5*(j + 1)))
    bound = max(bound, (j+1)**53 * (M-4*j)**10 * linear**9 * quad**4)
assert 153**320 * bound < 100**320 * M**80
```

Taking the norm over the \(d/2\) embeddings and then descending through any pure splits gives \(R_R(\psi)>153/100\) for every nonroot norm-one \(\psi\). In logarithmic Weil height this is \(h_{\rm W}(\psi)>\tfrac12\log(1.53)\). The weaker absolute height estimate in the general abelian theorem also applies at minimal dyadic conductor divisible by eight. The certificate here uses norm one at every archimedean place. [Ishak, Mossinghoff, Pinner and Wiles, Theorem 1(ii)](https://www.math.ksu.edu/about/personal/pinner/RevisedAmoroso.pdf#page=3)

For the center test in the theorem use \(L=1039/1000\), \(T=184/125\). The same triangle and decoding proof applies since \(LT<153/100\) and \(T\sum_{j=0}^6 1/j!>4\). More generally any fixed \(L<153\mathrm e/400\) works by choosing a rational \(T>4/\mathrm e\) with \(LT<153/100\). Each such \(L\) is below \(\sqrt2\), so the center search itself remains quasipolynomial.

## A nonprincipal example beyond the earlier cutoff

Set \(n=4096,\ p=65537,\ r=6561\), and take \(I=\mathfrak P^{-1}\) for \(\mathfrak P=(p,X-r)\). The Fermat prime \(p\) splits completely, \(r^{4096}=-1\bmod p\), and \(\mathfrak P\ne\bar{\mathfrak P}\). Here \(U=\bar{\mathfrak P}/\mathfrak P\) and \(\theta_0=1\) gives \(R_U(1)=p^{2/4096}<101/100\). An exact norm-one generator of \(U\) would have \(R_R=p^{2/4096}<5^{1/4}\), forcing it to be a root and its ideal to be \(R\), a contradiction. In particular \(I\) is nonprincipal. This distinction persists on extension to every higher dyadic degree: extending the ideals preserves their inequality and their normalized norm.

Use the metric of the degree-64 two-orbit example, extended by sending its signed shift to \(J^{64}\). In the zero coset \(R\) the lattice is the orthogonal sum of 64 copies of the degree-64 lattice. Its minimum is 63 and its squared determinant scale is \(g_{64}=(\det G_{64})^{1/64}\). The proved form inequality \(G_{64}\succeq(51/4)\mathrm{Id}\) remains true after extension. The nonzero cosets of \(\mathfrak P^{-1}/R\) have coefficient numerators \(t r^{-j}\bmod p\) with \(t\ne0,\ 0\le j<n\). The centered absolute numerators are distinct positive integers: equality up to sign for two different \(j\)'s would contradict the exact order \(2n\) of \(r\). Every word in such a coset therefore has physical grade at least
\[
       \frac{51}{4p^2}\frac{n(n+1)(2n+1)}6>68>63.
\]
The first shell is exactly the signed block placements of the known degree-64 winners. Passing to \(\mathfrak P^{-1}\) divides the covolume by \(p\). Thus the ratio in the new input is
\[
           \frac{\mu}{g}=\frac{63}{g_{64}}p^{2/4096}
                         =1.9703002178\ldots .
\]
For exact bounds use \(197^{4096}(\det G_{64})^{64}<6300^{4096}p^2<198^{4096}(\det G_{64})^{64}\), with the integer determinant in the linked calculation. Multiplying the Gram by \(p^2\) gives integral entries on the fractional ideal and preserves the ratio. Scalar extension of this entire example preserves both the minimum and determinant scale by the orthogonal block decomposition. The near-center test therefore gives an actual optimizer above 1.96167 in every dyadic degree at least 4096, even though the input center has no norm-one generator. [Two-orbit first-shell certificate](../../FULL_DEGREE_PHASE_PAIR.md#certifying-the-first-two-shells) · [Integer determinant](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#a-principal-ideal-on-which-the-value-search-finds-the-minimum)

## A nonprincipal family approaching two from either side

Fix \(n=32768,\ p=65537,\ \mathfrak P=(p,X-3)\) and \(I=\mathfrak P^{-1}\). Here \(3^n=-1\bmod p\), and the phase \(1\) satisfies the center test. For rational \(443/100\le a\le444/100\), take \(F_2=1,\ F_d=(a+\zeta_{2d})F_{d/2}\) at \(d=4,8,\ldots,n\) and set \(q(x)=q_0(F_n x)\). Clearing denominators gives an integral Gram with the same normalized ratio. [Tower product metric](LAGUERRE_VALUE_COSETS_AT_LARGER_RADII.md#where-the-larger-constant-helps)

On \(O_K\) a pure half-field block multiplies the previous grade by \(a^2+1\). Two nonzero blocks cost at least \(2(a-1)^2\) times the previous minimum, which exceeds the pure-block minimum throughout this interval. Thus the first shell in \(O_K\) consists of the signed monomials, of grade \((a^2+1)^{14}\). In every nonzero coset of \(I/O_K\) the absolute centered numerators are precisely \(1,\ldots,n\), since \(2n=p-1\). The coefficient grade there is at least \(S=n(n+1)/(6p)>1\). This also proves nonprincipality. If \(I=(b)\), then \(b/\bar b\) belongs to \(U=\bar{\mathfrak P}/\mathfrak P\subset I\) and has coefficient grade one, so it is an integral signed monomial. Such a unit cannot generate \(U\ne O_K\).

The physical grade of a word outside \(O_K\), divided by the monomial grade, is at least
\[
 S\left(\frac{(a-1)^2}{a^2+1}\right)^{14}>1.
\]
The lower bound increases with \(a\) and exceeds \(1.0544\) at \(443/100\) by integer powering. Thus the monomials are the entire first shell of \(I\). The determinant contributions \(N_{K_d/\mathbb Q}(a+\zeta_{2d})=a^d+1\) give
\[
 \kappa(a)=\frac{\mu}{g}
 =p^{2/n}\prod_{d=4,8,\ldots,n}
       \frac{1+a^{-2}}{(1+a^{-d})^{2/d}} .
\]
Each factor decreases strictly, since its logarithmic derivative is \((2/a)((a^d+1)^{-1}-(a^2+1)^{-1})\). The endpoint ratios are \(2.0040647193\ldots\) and \(1.9979759166\ldots\). For exact sign checks put \(D_a=\prod_d(1+a^{-d})^{2/d}\). On this interval \(1.001<D_a<1.002\). The first factor is at least \(\sqrt{1+(100/444)^4}>1.001\), and \(\log D_a<1/512+1/131072\). Use \(\exp(s)\le1/(1-s)\) for \(0\le s<1\). Also \(1<p^{2/n}<1.0007\) by integer powering. The rational inequalities
\[
  (1+(100/443)^2)^{14}>2(1.002),\qquad
  (1+(100/444)^2)^{14}(1.0007)<2(1.001)
\]
put the endpoint ratios on opposite sides of two. Rational parameters approach the crossing from both sides. Even this single fixed nonprincipal ideal that passes the center test therefore has integral metrics with arbitrarily small positive \(2-\mu/g\). Its explicit monomial optimizer works on both sides of two.
