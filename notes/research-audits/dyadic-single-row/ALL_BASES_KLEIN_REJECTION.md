# Exact centered Klein rejection on folded dyadic graphs

Let \(n\) tend to infinity through powers of two, let \(R=\mathbb Z[X]/(X^n+1)\) with its Euclidean coefficient norm, and set \(q=n\), \(Q=2q\). Sample \(S\) uniformly modulo \(qR\), conditioned on \(v_{1+X}(S)=1\). With \(H=1+2S/(1-S)\bmod QR\), write
\[
 \Lambda=\{(x,y)\in R^2:y=Hx\bmod QR\},
 \qquad Z_L(\beta)=\sum_{z\in L}e^{-\pi\beta\|z\|^2}.
\]
For every fixed \(0<\epsilon<1\), outside probability \(\exp(-\Omega_\epsilon(n))\), the squared minimum satisfies \(\mu(\Lambda)>(1-\epsilon)nQ/(\pi e)\), every shortest vector has both tracks nonzero before and after folding, and
\[
 Z_\Lambda(\sqrt2/Q)=1+\exp(-\Omega(n)).
\]
On each such input **every basis** for the ordinary centered Klein proposal at inverse squared width \(1/(\sqrt2 Q)\), with the standard exact rejection correction, requires \(\exp(\Omega_\epsilon(n))\) proposals on average. The expected cost is over the proposal draws after the graph and basis have been fixed. The proof supplies a direct lower bound on that cost. [Fold and scaled dual](HALVING_AND_BINARY_TRELLIS.md) · [Centered Klein identity and the separate upper certificate for enumeration](../../DUAL_TRIANGULAR_SHELL_COST.md)

## An elementary theta average at the ramified modulus

Initially take **unconditioned** uniform \(S\). Write \(G_S=\{(x,y):y=Sx\bmod qR\}\), \(\pi_0=1+X\), \(h=n\log_2 q\), and \(J_j=\pi_0^jR\) for \(0\le j\le h\). The ramification identities \(J_n=2R\), \(J_h=qR\), and \([R:J_j]=2^j\) follow from the dyadic cyclotomic polynomial (equivalently \(N(1+X)=2\) and \(2\) is totally ramified). Let \(\rho_w(L)=\sum_{z\in L}e^{-\pi\|z\|^2/w^2}\) and \(\theta(w)=\rho_w(\mathbb Z)\).

Fix \(a>1\). Group nonzero pairs by \(j=\min(v_{\pi_0}(x),h)\), with \(j=h\) for \(x=0\). Multiplication by \(x\bmod qR\) sends uniform \(S\) uniformly onto \(J_j/qR\). Its size is \(v=q^n/d\), where \(d=2^j\). Each nonzero pair in this stratum therefore has occurrence probability \(1/v\) if \(y\in J_j\) and zero otherwise. Enlarge the stratum to \(J_j^2\setminus\{(0,0)\}\), put \(L_j=d^{-1/n}J_j\), \(u=\sqrt{q/a}\,d^{-1/n}\), and obtain
\[
 \mathbb E[Z_{G_S}(a/q)-1]\ \le\
 \sum_{j=0}^h\frac{\rho_u(L_j)^2-1}{v}.
 \tag{1}
\]
The last stratum includes the pure pairs whose first entry is zero. The origin was excluded from each summation set before enlargement.

For \(j=ln+r\) with \(0\le r<n\), put \(c=2^{-r/n}\), so \(1/2<c\le1\). Then \(L_j=cJ_r\), of covolume one, and
\[
 2c\mathbb Z^n\subseteq L_j\subseteq c\mathbb Z^n,\qquad
 c^{-1}\mathbb Z^n\subseteq L_j^\#\subseteq(2c)^{-1}\mathbb Z^n.
\]
Thus \(\rho_u(L_j)\le\theta(u/c)^n\le\theta(2u)^n\). Poisson summation also gives \(\rho_u(L_j)=u^n\rho_{1/u}(L_j^\#)\le u^n\theta(2c/u)^n\le u^n\theta(2/u)^n\). These bounds use the dyadic modulus and the coefficient metric.

Take \(t=4\sqrt{\log n}\) (natural logarithms).

* For \(u\ge t\), \(\theta(2/u)^{2n}=1+o(1)\) uniformly, since \(\theta(w)-1=O(e^{-\pi/w^2})\) for \(w\le1\). Here \(u^{2n}/v=a^{-n}/d\). Summing these terms in (1) costs at most \((2+o(1))a^{-n}\).
* For \(1/t\le u\le t\), use \(\theta(w)\le1+w\) by comparison with the Gaussian integral. Since \(v^{1/n}=u\sqrt{aq}\), each term is bounded by \(((1+2t)^2t/\sqrt{aq})^n=\exp(-\Omega(n\log n))\).
* For \(u<1/t\), put \(b=v^{1/n}\ge1\). Now \(u^{-2}=aq/b^2\) and \(\theta(2u)^{2n}-1=O(n)e^{-\pi/(4u^2)}\) uniformly, using \(ne^{-\pi t^2/4}=o(1)\). With \(q=n\), the summand is at most
  \[
  O(n)\exp[-n(\log b+\pi a/(4b^2))]\le
  O(n)\exp[-n(1+\log(\pi a/2))/2].
  \]
  The minimum over \(b\ge1\) occurs at \(b^2=\pi a/2\).

There are \(O(n\log n)\) terms. For every fixed \(a>1\) the mean in (1) is exponentially small. For \(1<a<\pi e/2\) it is at most \((2+o(1))a^{-n}\), since the third range then has exponent strictly greater than \(\log a\). Conditioning on \(v_{\pi_0}(S)=1\) multiplies the upper bounds by at most four. In particular, Markov's inequality at \(a=\sqrt2\) gives \(Z_{G_S}(\sqrt2/q)-1\le e^{-n(\log 2)/4}\) with failure \(O(e^{-n(\log 2)/4})\). At \(a=e\), if \(\mu(G_S)\le(1-\epsilon)nq/(\pi e)\), one summand of \(Z_{G_S}(e/q)-1\) is at least \(e^{-(1-\epsilon)n}\), giving failure \(O(e^{-\epsilon n})\). The minimum threshold for mixed words also follows from the existing ideal-divisor ball count. Here the theta average controls the denominator needed below. [Uniform multiplier and prior counting results](../../manuscript/src/dyadic-decoding/uniform-graph.tex)

## The true first shell and the normalization of rejection

The similarity \((u,v)\mapsto(u-v,u+v)\) carries \(G_S\) onto \(\Lambda\) and doubles squared norms. In fact every original pair has \(x\equiv y\bmod 2R\), so \(u,v\) are integral, and the graph congruence is \(v=(S/(1-S))(u-v)\bmod qR\). Thus \(\mu(\Lambda)=2\mu(G_S)\) and \(Z_\Lambda(a/Q)=Z_{G_S}(a/q)\).

For \(v_{\pi_0}(S)=1\) the pure second child track lies in \(qR\) and the pure first track lies in \(q\pi_0^{-1}R\). The quotient \(\pi_0^{-1}R/R\) has order two, and the nontrivial coset has all \(n\) coefficients half-integral because \((1+X)^{-1}=(1-X+\cdots-X^{n-1})/2\). Both pure tracks have minimum at least \(q^2\) for \(n\ge4\). The child has dimension \(2n\) and covolume \(q^n\). Minkowski's ball bound gives \(\mu(G_S)\le(4/\pi)(n!)^{1/n}q<q^2\) for sufficiently large \(q=n\). Pure parent tracks have minimum \(Q^2\) since \(H\) is a unit modulo \(QR\). Hence all parent minima avoid those tracks as well as \(x=\pm y\), which unfold to the pure child tracks. [The two mixed shells](INTEGRAL_BULK_CONGRUENCE_PRICES.md)

The parent has covolume \(Q^n\) and \(Q\Lambda^\#=\{(u,v):u+\bar H v=0\bmod QR\}\). Coefficient conjugation is orthogonal and multiplication by \(\bar H\) is the adjoint of multiplication by \(H\). Hence \((x,y)\mapsto(-\bar y,\bar x)\) carries \(\Lambda\) isometrically onto \(Q\Lambda^\#\). For a basis of \(\Lambda\) with Gram–Schmidt lengths \(r_1,\ldots,r_{2n}\), let \(w^2=\sqrt2 Q\). The exact mean trial count of the standard centered Klein correction is
\[
 \frac{\prod_i\theta(w/r_i)}{\rho_w(\Lambda)}
   =\frac{\prod_i\theta(r_i/w)}{Z_\Lambda(w^2/Q^2)}
   =\frac{\prod_i\theta(r_i/w)}{Z_\Lambda(\sqrt2/Q)}.
 \tag{2}
\]
Indeed the proposal uses successive one-dimensional shifted Gaussian normalizers. Each is maximized by zero shift, and the all-zero path attains their product \(\prod_i\theta(w/r_i)\). The usual correction accepts in proportion to the actual product divided by this maximum. Summation gives the first expression. One-dimensional Poisson summation, \(\prod_i r_i=Q^n\), and lattice Poisson summation using \(Q\Lambda^\#\cong\Lambda\) give the second. In particular the denominator has inverse squared width \(\sqrt2/Q\) even though the proposal targets inverse squared width \(1/(\sqrt2 Q)\). [Standard centered rejection identity](../../DUAL_TRIANGULAR_SHELL_COST.md)

Write \(\mu=\mu(\Lambda)\). For any \(1\le k\le2n\) the first \(k\) basis vectors span a sublattice of covolume \(\prod_{i\le k}r_i\) in its span and minimum at least \(\mu\). Open balls of radius \(\sqrt\mu/2\) pack there. Each such ball has volume at least \((\sqrt{\mu/k})^k\) by an inscribed cube. Since \(\theta(x)\ge\max(1,x)\), (2) gives
\[
 \mathbb E[\text{proposals}\mid\Lambda,\text{basis}]
 \ \ge\ \frac{(\sqrt\mu/(w\sqrt{k}))^k}{Z_\Lambda(\sqrt2/Q)}.
\]
Take \(k=\lfloor\mu/(4w^2)\rfloor\). The lower bound on \(\mu\) gives \(k=\Omega_\epsilon(n)\), and the preceding Minkowski upper bound ensures \(k\le2n\). This gives \(2^k/(1+e^{-\Omega(n)})\) for every basis on the same graph. There is also a quantitative refinement: the exact \(k\)-ball volume and Stirling's formula give
\[
 \log\mathbb E[\text{proposals}\mid\Lambda,\text{basis}]
 \ge \tfrac{k}{2}\log\!\left(\frac{\pi e\mu}{2w^2k}\right)-O(\log n).
\]
The choice \(k=\lfloor\pi\mu/(2w^2)\rfloor\le2n\) therefore gives at least \(\pi\mu/(4w^2)-O(\log n)\), or \((1-\epsilon)n/(4e\sqrt2)-O(\log n)\). The probability event concerns the sampled slope and holds simultaneously for all choices of basis, including choices based on that slope. This analyzes exact correction of a centered Klein proposal at the displayed width. Arbitrary discrete-Gaussian samplers, other widths, and exact SVP algorithms have different costs.
