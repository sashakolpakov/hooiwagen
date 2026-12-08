# Gaussian mass on a random marked prime superideal

Averaging over the rational prime as well as the prime ideal gives a version of the dual Gaussian sparsification estimate of Hhan–Kim–Kim–Laarhoven within the original dyadic ring. On high-minimum ideals, the index needed to use Galactic's Gaussian sampler at the width of interest exceeds the index in their restriction argument by a factor of at least \(n^{n/2}\exp(-O(n))\). This affects the probability of recovering an original vector even when the index has polynomial bit length. [Hhan–Kim–Kim–Laarhoven, §3.1, equations (3.1)–(3.3) and Lemma 3.4](https://opencryptology.org/2026/2761.pdf#page=28)

## The random extension and its dual

Take dyadic \(n\ge2\), \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), a nonzero fractional ideal \(I\), and a totally positive \(\alpha\in K^+\). Set \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\), \(\|x\|=\sqrt{q(x)}\), \(d(L)=\operatorname{covol}(L)^{1/n}\) for full-rank \(L\), and
\[
 \rho_\sigma(T)=\sum_{y\in T}\exp(-\pi q(y)/\sigma^2).
\]
Logs are natural. The coefficient power basis at \(\alpha=1\) is orthonormal. Taking its dual and then accounting for multiplication by the ideal and the metric gives
\[
 d(I)=(N_{K/\mathbb Q}\alpha)^{1/(2n)}(NI)^{1/n},
 \qquad J=I^\#=(\alpha\bar I)^{-1},\qquad d(J)=1/d(I).
\]
Every finite-index marked superlattice \(S\supset I\) is \(A^{-1}I\) for the integral ideal \(A=IS^{-1}\), since \(R\) is Dedekind.

For an integer \(X\ge3\), let \(L_X\) count rational primes \(X\le p<2X\) congruent to \(1\bmod 2n\). Assume \(L_X>0\). Choose one uniformly and then one of its \(n\) places \(P\) uniformly. The superideal \(S=P^{-1}I\) has index \(p\), and \(S^\#=\bar P J\). Conjugation preserves the uniform place distribution. If \(p\) alone is fixed, a nonzero residue of \(J/pJ\) supported at a single CRT component survives in \(\bar P J\) with probability \((n-1)/n\). Thus the pointwise \(1/p\) estimate for an ordinary random hyperplane requires a replacement.

**Prime averaging lemma.** For every \(\sigma>0\) put
\[
 C_X(\sigma)=\frac{\log(1+\sigma\sqrt{n/(2\pi)}/d(J))}{L_X\log X}.
\]
Then
\[
 \mathbb E_P\,\rho_\sigma(S^\#\setminus\{0\})
 \le C_X(\sigma)\rho_\sigma(J).                                      \tag{1}
\]
With probability at least \(1-\delta\), the nonzero mass is at most \(C_X(\sigma)\rho_\sigma(J)/\delta\). The zero point contributes exactly one separately.

*Proof.* For nonzero \(y\in J\) its integral cofactor \(C_y=(y)J^{-1}\) satisfies
\[
 1\le NC_y=|N_{K/\mathbb Q}y|/NJ\le(\|y\|/d(J))^n .
\]
The inequality is AM–GM on the \(n\) conjugate values of \(\alpha y\bar y\). Survival is equivalent to \(\bar P\mid C_y\). Each distinct such place costs at least \(\log X\) in \(\log NC_y\), including when several places over the same rational prime divide the cofactor. Therefore
\[
 \Pr[y\in S^\#]\le
 \min\!\left(1,\frac{\log NC_y}{nL_X\log X}\right).
\]
Average this inequality under \(Y\sim D_{J,\sigma}\). Use \(\log(1+\|y\|/d(J))\) to bound \(\log(\|y\|/d(J))\) on nonzero vectors and assign contribution zero at \(y=0\). Poisson gives \(\rho_\sigma(J)=\sigma^n\rho_{1/\sigma}(I)/\operatorname{covol}(J)\). Differentiating its logarithm with respect to \(\log\sigma\) yields \(2\pi\mathbb E q(Y)/\sigma^2\le n\), as the dual factor decreases with \(\sigma\). Jensen and Cauchy–Schwarz now give (1). The tail estimate follows by Markov's inequality.

For example, put \(\sigma=1/t\). If \(C_X(1/t)\rho_{1/t}(J)\le\delta\varepsilon\), then with probability at least \(1-\delta\) one has \(\rho_{1/t}(S^\#\setminus\{0\})\le\varepsilon\). On that event Poisson summation gives, simultaneously for every \(\chi\ge1\),
\[
 \frac{\rho_{\chi t}(S)}{\rho_t(I)}
 =\chi^n p\,\frac{\rho_{1/(\chi t)}(S^\#)}{\rho_{1/t}(J)}
 \le \frac{2X(1+\varepsilon)\chi^n}{\rho_{1/t}(J)} .
\]
This is a sampling-probability statement. Testing the parent Gaussian-mass premise on an arbitrary input is a separate operation.

## Prime supply and bit cost

The finite inequalities above use \(L_X\) exactly. Under \(L_X\ge X/(4n\log(2X))\), one obtains \(C_X(\sigma)\le8n\log(1+\sigma\sqrt{n/(2\pi)}/d(J))/X\). Siegel–Walfisz gives this count for sufficiently large \(X\) whenever \(2n\le(\log X)^A\) for a fixed \(A\). For example \(X\ge\exp(n^\nu)\) for fixed \(\nu>0\) suffices. Siegel–Walfisz alone does not give the count at \(X=n^c\). [Koukoulopoulos, *The Distribution of Prime Numbers*, Theorem 12.1](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=129)

The powerful-modulus theorem of Thorner–Zaman gives a stronger effective range for this modulus. For example \(2n\le X^{1/4}\) suffices for large \(X\). Take \(x=2X,\ h=X\), modulus \(2n\), residue \(1\) in Corollary 3.1. The squarefree part of \(2n\) is 2, so the discussion following the corollary excludes the exceptional zero for all sufficiently large dyadic moduli. For the finitely many smaller moduli one can use the effective fixed-modulus estimate, or the corollary with its fixed exceptional term tending to one. In the large-modulus case \(h/\varphi(2n)=X/n\gg x^{3/4}\), which suffices for \(\theta=7/12,\ \varepsilon=1/12\). The denominator in the exponential error is \(o(\log x)\). The weighted prime count is therefore \((1+o(1))X/n\). Division by \(\log(2X)\) and the possible endpoint corrections give the displayed lower bound. [Thorner–Zaman, §3.1, Corollary 3.1 and the paragraph following it](https://arxiv.org/html/2108.10878#S3.SS1)

Choose a uniformly random integer among the \(T\le X/(2n)+1\) eligible residues in the interval and test primality deterministically. Each trial succeeds with probability \(L_X/T\), and the first prime obtained is uniform. Capping at \(k\) trials gives failure probability at most \(\exp(-kL_X/T)\) and the same distribution conditional on success. In either density range, \(O(\log X\log(2/\delta))\) trials suffice for failure probability \(\delta\). For the place, raise a uniform element of \(\mathbb F_p^\times\) to \((p-1)/(2n)\) and repeat until its \(n\)-th power is \(-1\). Success takes two trials on average and gives a uniform primitive root \(r\), hence \(P=(p,\zeta-r)\). The superideal can be built by rational lattice arithmetic from
\[
 P^{-1}I=p^{-1}I\ \cap\ (\zeta-r)^{-1}I .
\]
The same formula uses the input marking matrix in place of \(\zeta\) when the fractional-ideal chart is hidden. Sampling and forming the marked lattice have expected bit cost polynomial in \(n,\log X\) and the written input in the density ranges. Both random loops can be capped with the stated confidence at polynomial cost. No enumeration of the \(p\) elements of the quotient or factorization of \(p-1\) is needed.

## Width and rejection at a high first minimum

Write \(\lambda=\lambda_1(I)\) and assume \(\lambda^2/d(I)^2\asymp n\), as attained on canonical unitary ideals. Fix \(s\asymp\lambda/\sqrt n\), so \(s\asymp d(I)\). For \(s\le C\lambda/\sqrt n\), disjoint radius-\(\lambda/2\) balls give
\[
 \rho_s(I)\le1+\sum_{j\ge1}(2j+3)^n e^{-\pi n j^2/C^2}
 \le\exp(O_C(n)).
\]
The annuli are \(j\lambda\le\|x\|<(j+1)\lambda\); the Gaussian dominates the polynomial in \(j\) in the tail. Hhan–Kim–Kim–Laarhoven's Lemma 3.4 takes \(p\asymp\rho_{\sqrt2/s}(J)\) at \(t=s/\sqrt2\). Poisson gives \(\rho_{\sqrt2/s}(J)=(\sqrt2\,d(I)/s)^n\rho_{s/\sqrt2}(I)\le\exp(O(n))\). Even increasing this index by a polynomial factor changes \(d(I)\) by at most a constant factor when passing to the superideal. [High-minimum canonical classes](../../IDEAL_CLASS_MINIMUM.md) · [Restriction probability in §3.1](https://opencryptology.org/2026/2761.pdf#page=29)

Galactic Theorem B(d) guarantees width \(s\ge F_n\eta_{\det}(S)\), with \(F_n=(\sqrt n+\sqrt{14\log(2/\epsilon)})/\sqrt{2\pi}\). Taking the entire dual in the definition gives \(\eta_{\det}(S)\ge d(S)\). Thus to meet its sufficient hypothesis at \(s\asymp d(I)\) one needs
\[
 [S:I]\ge (F_nd(I)/s)^n\ge n^{n/2}\exp(-O(n)).
\]
For any such extension, Poisson gives \(\rho_s(S)\ge s^n/\operatorname{covol}(S)\ge F_n^n\). The probability that one exact centered sample belongs to \(I\), including the zero point, satisfies
\[
 \frac{\rho_s(I)}{\rho_s(S)}\le n^{-n/2}\exp(O(n)).
\]
At *any* eligible width the chance of directly returning a shortest word is at most \(3^n/F_n^n\), since packing bounds the number of shortest points by \(3^n\). These estimates are uniform over all choices of \(S\). For approximate samples one adds the chosen total variation error per draw. [Galactic Theorem B(d)](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L448)

Thus the random marked extension supplies a dual smoothing estimate and a Poisson mass comparison. Direct restriction from the available Galactic width incurs the displayed rejection cost. The correlated lists and joins in the later sections of Hhan–Kim–Kim–Laarhoven have separate representation counts. Equation (1) supplies no bound sufficient to produce those successful joins in quasipolynomial time.
