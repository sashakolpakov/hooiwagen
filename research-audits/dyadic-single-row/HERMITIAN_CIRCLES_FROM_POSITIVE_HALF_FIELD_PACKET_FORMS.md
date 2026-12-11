# A Hermitian circle that contains the phase of a shortest word

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n=2m\ge8\). Put \(R=O_K\). Write \(E=\mathbb Q(\eta)\), \(\eta=\zeta^2\), and \(\tau\zeta=-\zeta\). For a totally positive real field weight \(b\), use \(q_b(w)=\operatorname{av}(b w\bar w)\), with trace normalized using the degree of the field in which it is taken. The phase of a nonzero word is \(z=x/\tau x\).

## An original-Gram test

In any acquired scalar chart \(I=eJR\), \(J=(I/e)\cap E\), write \(x=e(p+\zeta q)\) with \(p,q\in J\). Test the ideal equality. The two diagonal restrictions of the Gram are identical after identifying the copies by multiplication by \(\zeta\). Write this common form \(q_\beta\). Enumerate the roots of unity \(t\) of \(E\). Solve a rational linear program for \(u,c_t\ge0\) requiring equality of the following **ordinary Grams** on all pairs of integral basis vectors.
\[
 q(x)=u\{q_\beta(p)+q_\beta(q)\}+\sum_t c_t q_\beta(p+tq).
 \tag{1}
\]
The diagonal forces \(u+\sum_t c_t=1\). This test, its rational witness and the following phase list have polynomial bit cost once the chart is acquired.

Write \(b=\mu(J,q_\beta)\) only in the proof. A pure word attains \(b\). A word with both coordinates and all \(p+tq\) for \(c_t>0\) nonzero costs at least \((1+u)b\). Thus some first word is pure or has \(p=-tq\) for an active \(t\), including when \(u=0\). The source-only phase list is
\[
 (e/\tau e)\left\{1,-1,\ (t-\zeta)/(t+\zeta):c_t>0\right\}.
\]
Each listed phase \(a\) has \(a\tau a=1\). Choose \(\lambda=\zeta+\zeta^{-1}\), so \(\tau\lambda=-\lambda\ne\lambda\). The single nondegenerate Hermitian circle
\[
 F_a(z)=z\bar z+i\lambda\bar a z-i\lambda a\bar z-a\bar a=0
 \tag{2}
\]
has center \(i\lambda a\) and positive squared radius \((1+\lambda^2)a\bar a\) at each embedding. Multiplying its reciprocal \(z\bar z\,(\tau F_a)(1/z,1/\bar z)\) by \(-a\bar a\) replaces \(\lambda\) by \(\tau\lambda\). Subtraction forces \(z/a\) real, and substitution gives \(z=\pm a\). Thus each circle together with the automatic reciprocal returns at most two half-field lines. An original minimum occurs on a listed line. Optimizing on the inherited lower-field sections has its own cost.

## An acquired circle with strictly mixed minima at linear normalized grade

Take \(m\) divisible by four and sufficiently large. Write \(F=\mathbb Q(\eta^4)\) and \(J=J_0O_E\) for a canonical unitary ideal \(J_0\) of \(O_F\). Put \(I=JR\), \(\mu_0=\mu(J_0,q_0)\), where \(q_0\) denotes the unweighted coefficient norm, and set
\[
 \beta=|1-\eta|^{-2},\qquad u=(16m^2)^{-1},\qquad s=(1-u)/2,
 \qquad \alpha=\beta[1+s(\zeta+\bar\zeta)].
\]
The bracket is totally positive. Relative trace to \(E\) gives (1) for \(q_\alpha\) with \(c_1=c_\eta=s\) and all other \(c_t=0\).

Here \(\mu(J,q_\beta)=\mu_0\). In the unweighted metric \(J_0O_E\) consists of four orthogonal copies of \(J_0\), by the power basis over \(F\). To pass to \((1-\eta)^{-1}J\), write a word as \(\sum_{j=0}^3\eta^j y_j\). The condition \((1-\eta)y\in J\) makes all four coordinates congruent modulo \(J_0\), with \((1-\eta^4)y_j\in J_0\) for every \(j\). Outside \(J\) all four of these last words are nonzero. Each coordinate costs at least \(\mu_0/4\) since multiplication by \(1-\eta^4\) has operator norm at most two. Words inside \(J\) already attain \(\mu_0\).

Every pure original word consequently costs at least \(\mu_0\). If \(w\) is any first of \(J_0\), the test word \((p,q)=(-w,w)\) costs \(2u q_\beta(w)+s\mu_0<\mu_0\), since \(\max|1-\eta|^{-2}\le m^2\) at all embeddings. This word establishes the inequality without being an input. Every original first therefore has \(p+q=0\) or \(p+\eta q=0\). The two phases are opposite, so (2) for \(a=(1-\zeta)/(1+\zeta)\) suffices. At least one of these last two readings is nonzero for every nonzero input, giving \(\mu(I,q_\alpha)\ge s\mu_0\). The ideal has norm one. Its squared determinant scale is \(\operatorname{GM}(\alpha)\le\operatorname{GM}(\beta)=2^{-2/m}\), by the arithmetic mean bound on the positive bracket. The known canonical families with \(\mu_0=\Omega([F:\mathbb Q])\) give linear normalized minimum here. [Canonical high-minimum ideals](../../IDEAL_CLASS_MINIMUM.md)

An arbitrary original marked presentation of this family suffices to find the circle. From the recovered fractional ideal and weight, divide the physical weight by the known bracket \(1+s(\zeta+\bar\zeta)\), with \(s\) determined by the degree. On the same integral lattice this auxiliary Gram has an exact integral parity split. To find its two lines, list the generators \(c\) of \(I/\tau I\) with \(c\bar c=\tau\alpha'/\alpha'\), where \(\alpha'\) is the auxiliary weight, by the prescribed-generator algorithm and all root multiples. Test \(c\tau c=1\), solve \(e=c\tau e\) by rational linear algebra, and check \(I/e=((I/e)\cap E)R\). The true chart has \(c=e/\tau e\), so occurs on this list. A different recovered frame can change the address through \(e/\tau e\). Test (1) on the **original** Gram in each chart. For the special two-reading shape also check the two coefficients equal \(s\) and the displayed \(u\). On its true chart the strict mixed-minimum argument supplies (2) with the transported \(a\). Taking the union over all charts with that shape gives a polynomial-size circle bank. This acquisition uses neither a pointed vector nor the value \(\mu_0\). [Unary parity recognition and prescribed generators](ACQUIRING_INTEGRAL_PARITY_SPLITS_AND_THEIR_LEAST_DISTORTION.md)

## Recovering the unknown rational tilt and its tap from the marked Gram

Suppose more generally there is a hidden \(I=eJR\) with
\[
  \alpha e\bar e=\beta(1+s\rho),\qquad
  \rho=\zeta^r+\zeta^{-r},\qquad r\text{ odd},\qquad
  s=b/a,\quad a>0,\quad (a,b)=1,\quad |s|\le1/2,
\]
where \(\beta\) is any positive weight in \(E^+\). The tap \(r\), the rational \(s\), the scalar frame and the lower ideal can all be unknown. The denominator \(a\) has no numerical size bound. Enumerate the odd residues \(r\bmod 2n\). For each one put \(D=(\alpha I\bar I)/\tau(\alpha I\bar I)\). This is invariant under a change of scalar coordinates. For \(H=a+b\rho\), the hidden chart implies \(D=(H)/(\tau H)\), since all other ideal factors descend to \(E\).

The two principal ideals \((H)\) and \((\tau H)=(a-b\rho)\) are coprime away from two. Indeed a common odd prime would divide \(2a\) and \(2b\rho\), whereas \(\rho=\zeta^{-r}(1+\eta^r)\) has only dyadic support. At \(\pi=1-\zeta\) one has \(v_\pi(\rho)=2\). Consequently \(v_\pi(H)=0\) for odd \(a\) and equals two for even \(a\). Compute the positive part \(D_+=D/(D+R)\) by ordinary ideal arithmetic. The only possibilities for \((H)\) are \(D_+\) and \(\pi^2D_+\).

For each such integral ideal \(V\), compute \(V\cap(\mathbb Z+\mathbb Z\rho)\) by integer linear algebra. Its nonzero elements satisfy \(q_0(w)\ge\delta=(NV)^{2/n}\) by the norm bound. The geometric mean of the positive vector of conjugates of \(1+s\rho\) is at least \(1/2\). Indeed it is log-concave in \(s\), and at both endpoints its value is \(2^{2/n}/2\), from \(1\pm\rho/2=|1\pm\zeta^r|^2/2\). Thus on the true ideal \(\delta^{1/2}=\operatorname{GM}(H)\ge a/2\). Since \(q_0(H)=a^2+2b^2\), one has \(q_0(H)\le6\delta\). Enumerate this closed ball in the actual rank-two lattice, comparing to \(\lfloor6\delta\rfloor\) by integer powers. Its cardinality is at most \((1+2\sqrt6)^2\) by disjoint-ball packing, including on a false trial. Ordinary exact dimension-two reduction and enumeration take polynomial time in the original bit length. Filter the written pairs by sign, coprimality, the bound on \(s\), and exact ideal equality \((a+b\rho)=V\).

For every candidate divide the weight by \(1+s\rho\) and run the preceding parity and chart checks. On the true chart (1) holds with \(u=1-2|s|\) and two weights \(|s|\) on the roots \(\operatorname{sign}(s)\zeta^{1-r}\) and \(\operatorname{sign}(s)\zeta^{1+r}\) of \(E\). For \(s=0\) use \(u=1\) alone. This follows by comparing the cross coefficient \(\beta s\zeta\rho\) of \(\bar p q\) in the relative trace. Testing every chart on the original Gram provides the minimum-bearing circle bank even at \(|s|=1/2\), where the original within-pair distortion can grow quadratically with \(n\).

## An unknown logarithmic set of taps

In the hidden chart replace \(1+s\rho\) by \(H/a\), where
\[
 H=a+\sum_{r\in S}b_r\rho_r,\qquad \rho_r=\zeta^r+\zeta^{-r},\qquad
 a>0,\quad \gcd(a,(b_r)_{r\in S})=1,\quad 2\sum_{r\in S}|b_r|\le a .
\]
Take distinct odd frequencies \(1\le r<m\), so that their two power-basis positions \(r,n-r\) are all distinct. Every odd frequency has such a representative up to sign. Suppose \(|S|\le k\) and each odd prime divisor of \(a\) is \(3\) or \(5\bmod 8\). In particular an arbitrary power-of-two denominator is allowed. Neither the denominator nor its factors, the support or any tilt coefficient is supplied.

As above the computable \(D\) equals \((H)/(\tau H)\) in the true chart. A common odd prime of \(H\) and \(\tau H\) divides their sum \(2a\). Its rational prime \(p\) is inert in \(K^+\): \(v_2(p^{2^j}-1)=j+2\) for \(j\ge1\), and no positive power smaller than \(n/2\) can be \(\pm1\bmod 2n\) (even powers are \(1\bmod 8\), and odd powers are \(3\) or \(5\bmod 8\)). As \(H\) is real, divisibility at one place of \(K\) over this \(p\) forces \(H\in pO_{K^+}\subset pR\). Disjoint coefficient supports contradict the primitive integer tuple. At the ramified prime \(v_\pi(H)<n\), since \(2R=\pi^nR\) as ideals and the coordinates of \(H\) are primitive. Thus the true \((H)\) is one of the \(n\) integral ideals \(\pi^jD_+\), \(0\le j<n\).

Enumerate supports up to size \(k\) and intersect each trial ideal \(V\) with \(\mathbb Z+\sum_{r\in S}\mathbb Z\rho_r\). The conjugate vector of \(H/a\) is a convex combination of those of \(1\) and \(1\pm\rho_r/2\), so positivity and log-concavity again give \(\operatorname{GM}(H)\ge a/2\). Disjoint coefficients give \(q_0(H)=a^2+2\sum b_r^2\le3a^2/2\). Enumerate the same closed ball through \(6(NV)^{2/n}\). In rank \(d\le k+1\) this takes \(2^{O(d^2)}\operatorname{poly}(\beta_{\rm in},n)\) even on false trials: every nonzero vector has squared norm at least \(\delta=(NV)^{2/n}\), so an LLL basis has squared Gram--Schmidt lengths at positions \(j\) at least \(2^{1-j}\delta\). The ordinary coordinate intervals in backward enumeration have width \(O(2^{j/2})\). Use the exact integer cutoff as before and verify the ideal, coefficient and positivity conditions. No prime factor test on output denominators is needed for soundness.

For each candidate run the same auxiliary parity recognition followed by the original-Gram test. The true nonzero coefficient \(b_r\) contributes the two roots \(\operatorname{sign}(b_r)\zeta^{1-r}\), \(\operatorname{sign}(b_r)\zeta^{1+r}\), of weight \(|b_r|/a\) each. Repeated roots have their weights added and \(u=1-2\sum |b_r|/a\). Consequently at least one acquired circle contains the phase of an original first. The total time is \(n^{O(k+1)}2^{O((k+1)^2)}\operatorname{poly}(\beta_{\rm in})\) with a fixed exponent of the original bit length. In particular logarithmic support has strict quasipolynomial cost. The single-tap result above permits arbitrary denominators, including primes split in \(K^+\).
