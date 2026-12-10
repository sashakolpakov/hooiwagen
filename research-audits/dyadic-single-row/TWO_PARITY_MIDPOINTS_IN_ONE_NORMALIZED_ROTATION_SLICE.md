# Two parity midpoints in one normalized rotation slice

Let \(n\ge4\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), \(\pi=1-\zeta_{2n}\), and \(J\) the primitive mark of any nonzero projective \(R\)-lattice \(L\). Write \(q(x)=B(x,x)\) for any positive rational invariant squared norm and \(\mu\) for its nonzero minimum. Use the prescribed zero-digit affine representative of each root orbit on each exact valuation and unit pivot stratum. The same proof works for any fixed choice of the prescribed digits on each stratum. [Construction and bit cost of the affine representatives](ONE_AFFINE_REPRESENTATIVE_PER_ROOT_ORBIT.md)

Consider pairs \(a,b\) of distinct, nonantipodal words in a common normalized slice satisfying \(a\equiv b\pmod{2L}\). Their minimum sum of squared grades is **exactly \(4\mu\)**. Each minimizing pair gives two original shortest words, \((a+b)/2\) and \((a-b)/2\). At least one minimizing pair has each grade at most \((2+2\delta_n)\mu\), where
\[
  l=1+\log_2(n/2),\qquad
  \delta_n=\min\left\{\frac12,\frac{\pi_{\rm circ}}{2(H_{l-1}-1+1/l)}\right\},
  \qquad H_b=\sum_{j=1}^b j^{-1}.
\]
Here \(\pi_{\rm circ}=3.14159\ldots\) is the real circle constant. In particular the maximum grade is at most \(3\mu\) in every degree and \((2+O(1/\log\log n))\mu\) asymptotically. The common affine slice and the common binary residue are existential. Finding the optimal pair inside one of them remains an optimization problem.

## The midpoint criterion and the sign digit

The congruence gives two original nonzero lattice midpoints. The parallelogram identity gives \(q(a)+q(b)=2q((a+b)/2)+2q((a-b)/2)\ge4\mu\), with equality exactly when both are shortest.

For attainment choose any shortest \(x\), and for any shift \(j\) with \(1\le j<n\), \(j\ne n/2\), use
\[
                A=(1+J^j)x,\qquad B'=(1-J^j)x .
\]
Both multipliers are nonzero and have the same \(\pi\)-valuation \(d=2^{v_2(j)}\le n/4\). Indeed \(1+\zeta^j=1-\zeta^{n+j}\) and \(j,n+j\) have the same 2-adic valuation. Thus both words have valuation \(v+d\), where \(v=v_\pi(x;L)\). After division by \(\pi^{v+d}\), their residues at \(\pi\) agree, so they have the same first unit pivot in the same local basis. At that pivot their units differ by an element of valuation \(n-d\), because their difference before division is \(2J^j x\) and the pivot of \(\pi^{-v}x\) is a unit. Multiplying *both* words by any common root preserves that difference valuation. Their affine pivot parameters \((u-1)/\pi\) consequently agree through all indices strictly below \(n-d-1\). The last pivot before the sign has index \(n/2-1<n-d-1\), also for even \(j\). The ascending digit algorithm applies the same root through that pivot; at the final sign digit, the two required signs may differ. The normalized words therefore have the form \(a=\rho A,\ b=\pm\rho B'\) for a common root \(\rho\). They still agree modulo \(2L\). Their unordered midpoints up to signs are \(\rho x,\rho J^j x\).

The two full root orbits are distinct. Otherwise \((1+\zeta^j)/(1-\zeta^j)\) would be a root of unity, by torsion freeness and \(x\ne0\). Equality of its complex absolute value with one at the defining embedding would give \(\operatorname{Re}(\zeta^j)=0\), which forces the excluded quadrant shift. Both constructed words have grade at least \(\mu\), so their sum \(4\mu\) bounds each by \(3\mu\). For this last bound one can always use \(j=1\) and valuations \(v+1\le n/2\). The improved cap below permits \(v+d\le3n/4-1\). These bounds include the endpoint beyond the valuation strata one would use solely to search for a shortest word itself.

## A nonquadrant shift with small real correlation

Write \(i=J^{n/2}\) for the orthogonal complex structure and give the real space the complex inner product \(H(u,w)=B(u,w)-\mathrm i B(u,iw)\), linear in the second variable. Take the \(n/2\) unit vectors \(v_j=J^j x/\sqrt\mu\), \(0\le j<n/2\). Orient each pair from \(v_a\) to \(v_b\) if \(\operatorname{Im} H(v_a,v_b)>0\), breaking zero ties arbitrarily. This tournament has a transitive subfamily of at least \(l\) vertices. In a tournament of \(2^h\) vertices choose one vertex; at least \(2^{h-1}\) of the others precede it or follow it. Induction on such a side gives \(h+1\). In the transitive order \(w_0,\ldots,w_{l-1}\), all the forward imaginary parts are nonnegative.

For \(F(\theta)=\sum_{j<l}w_j e^{\mathrm i j\theta}\), the Fourier coefficient \((2\pi_{\rm circ})^{-1}\int_0^{2\pi_{\rm circ}}(\theta-\pi_{\rm circ})e^{\mathrm i t\theta}\,d\theta=-\mathrm i/t\) for every nonzero integer \(t\). Expansion and Parseval give
\[
  2\sum_{j<k}\frac{\operatorname{Im}H(w_j,w_k)}{k-j}
   =\frac1{2\pi_{\rm circ}}\int_0^{2\pi_{\rm circ}}(\theta-\pi_{\rm circ})\|F(\theta)\|^2\,d\theta
   \le \pi_{\rm circ} l .
\]
The weight sum is \(l H_{l-1}-(l-1)\). Some off-diagonal pair of original indices \(a,b\) consequently has imaginary part of absolute value at most the second expression defining \(\delta_n\). The shift \(j=n/2+b-a\) lies strictly between zero and \(n\), and differs from \(n/2\). Mark invariance gives \(|B(x,J^j x)|/\mu=|\operatorname{Im}H(v_a,v_b)|\). Independently every such shift gives \(|B(x,J^j x)|/\mu\le1/2\) by the preceding \(3\mu\) bound. Since the two grades are \(2\mu\pm2B(x,J^j x)\), this proves the claim. With an integral bilinear Gram, \(\mu\delta_n<1\) even forces a zero correlation and both grades exactly \(2\mu\).

There are only \(n-2\) candidate shifts. The existence argument uses the unknown \(x\); it gives no input-only choice of a successful binary residue. Given a pair, all midpoint, congruence, grade and normalization operations have polynomial written-bit cost. Conversely a single original shortest word explicitly generates an optimal pair, with an admissible shift found by scanning the exact rational correlations. On a lower-packet first word, orthogonality of the two packets supplies the exact \(2\mu\) cap using \(j=1\); a unitary scalar transport preserves that correlation.

An odd shift always suffices for the asymptotic individual grade bound, and its valuation increment is one. A quantitative improvement follows by Fourier analysis on the marked orbit. [Odd shifts and quantitative error](ODD_ROTATIONS_WITH_SMALL_PHYSICAL_CORRELATION.md)
