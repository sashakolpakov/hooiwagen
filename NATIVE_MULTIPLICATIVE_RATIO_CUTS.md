# Cut a coarse ratio chart by a multiplicative boundary

Let \(R=\mathbb Z[\zeta]\), where \(\zeta\) has order \(2n\), \(n=2m\ge8\) is dyadic, and \(K=\mathbb Q(\zeta)\). The original native lattice is \(P=(p,\zeta-\omega)\), with \(p\) odd and split. Let \(q(f)\) denote the squared coefficient norm, and write
\[
 \sigma(\zeta)=\zeta^5,\quad \tau=\sigma^b,\quad
 \tau(\zeta)=\zeta^{-3},\quad
 Q(Z)=2-Z-Z^b,\quad
 h=\frac{f^2}{\sigma(f)\tau(f)} .
\]
For an integer group-ring row \(e\) in \(\mathbb Z[Z]/(Z^m-1)\) and a nonzero field element \(z\), put \(e[z]=\prod_i \sigma^i(z)^{e_i}\). In particular \(h=Q[f]\). A multiplicative law on a whole dyadic chart can give a cut even if the chart fails the additive conjugate-rank test.

## Clearing the canceled boundary

Suppose every ratio in a written chart obeys \(e[h]\equiv \kappa\bmod 2^A R_2\), where \(\kappa\) is a root of unity and \(R_2=R\otimes\mathbb Z_2\). Compute \(v=eQ\) in the cyclic group ring before clearing denominators. Its coefficient sum is zero. Write \(v=v_+-v_-\) with disjoint nonnegative parts and \(d=\|v\|_1/2\). For a covered candidate put
\[
 F_+(f)=\prod_i \sigma^i(f)^{(v_+)_i},\qquad
 F_-(f)=\prod_i \sigma^i(f)^{(v_-)_i},\qquad
 D=F_+(f)-\kappa F_-(f).
\]
Both products have degree \(d\). Thus the archimedean cost depends on the canceled boundary \(v\) even when \(e\) has many entries or large exponents.

Index all split places by \(j\) odd modulo \(2n\), where \(P_j\) is the place \(\zeta\mapsto\omega^j\), and let \(\delta_j=v_{P_j}(f)\) be a written valuation panel. Set
\[
 L^\pm_j=\sum_i (v_\pm)_i \delta_{5^i j},\qquad E=\sum_j\min(L^+_j,L^-_j).
\]
If \(L^+_j\ne L^-_j\) anywhere, then \(D\ne0\), since \(\kappa\) is a local unit. The original p-part of the norm of \(D\) is at least \(p^E\). At the dyadic place let \(\pi=1+\zeta\) and let \(t\) be a lower bound on \(v_\pi(f)\). The common local ratio congruence makes \(D\) divisible by \(2^A\pi^{dt}\). These two ideals are coprime.

For \(q(f)\le B\), Hölder's inequality and Parseval give
\[
 \frac1n\sum_{\rho}|F_\pm(f)_\rho|^{2/d}\le B
\]
when \(d\ge1\). For \(d\ge2\), the inequality \((x+y)^{2/d}\le x^{2/d}+y^{2/d}\) then gives \(|N(D)|^{1/n}\le (2B)^{d/2}\), using AM–GM over the embeddings. For \(d=1\), the triangle inequality and Cauchy–Schwarz instead give \(|N(D)|^{1/n}\le2\sqrt B\). Therefore the exact comparison
\[
       2^A\,2^{dt/n}\,p^{E/n}>2^{\max(1,d/2)} B^{d/2}
\]
excludes the entire chart on a panel with unequal term valuations. The theorem applies with \(t=0\) if that order has not been measured. Squaring and raising to the \(n\)-th power makes this an integer comparison. Repeating over all original-prime panels is quasipolynomial when \(p\ge 2^{cn}\) and \(B\) is polynomial, since \(\sum_j\delta_j=O(\log B)\).

For example, for \(e=\sum_{0\le s<L,\,0\le t<J} Z^{s+bt}\) one has \(d\le L+J\). Indeed \(Q=(1-Z)+(1-Z^b)\), and multiplying by either summand telescopes one coordinate of the rectangle. A single interval \(e=1+Z+\cdots+Z^{L-1}\) has \(d\le1+\min(b,m-b,L,m-L)\), measured for \(0\le b<m\). The exponent count \(LJ\), or the interval length, need not enter the archimedean threshold.

## Verify the whole chart and acquire unknown low-degree boundaries

A square-zero chart is given by a base unit \(h_0\) modulo \(2^A\) and an additive generator matrix for \(U\subset R/2^{A-k}R\), with its ratios represented as \(h=h_0(1+2^k u)\), \(u\in U\), and \(2k\ge A\). The generator matrix may have high rank and the chart may contain exponentially many ratios. For every signed exponent row,
\[
 e[h]\equiv e[h_0]\left(1+2^k\sum_i e_i\sigma^i(u)\right)\pmod {2^A}.
\]
Thus a modular field calculation on the base and one linear check per generator suffice to certify the same root-of-unity value on the whole chart.

There is also a blind search for all laws of physical degree at most \(D_0\). First restrict the chart to \(\operatorname{Norm}_{K/\mathbb Q(i)}h=1\bmod2^A\), as holds for every genuine ratio by telescoping. The displayed formula for the full-orbit norm gives an affine linear congruence on \(U\). If the restriction is nonempty, find one point by integral normal form, update the base and retain the kernel directions. Enumerate all \(v\) with \(\|v\|_1\le2D_0\) and coefficient sum zero by writing \(v\) as at most \(D_0\) signed differences of monomials. There are \(m^{O(D_0+1)}\) possibilities. A precomputed Smith form for multiplication by \(Q\) detects its integral image and gives a preimage \(e\) for each. The kernel consists of the integer multiples of the full-orbit sum, since the sole zero of \(Q\) among the \(m\)-th roots of unity is 1. Therefore the choice of preimage is immaterial on the restricted chart. Compute its base value, compare it with the \(2n\) roots of unity and check the generators. The search does not enumerate the ratios or the exponent rows \(e\). Its quasipolynomial regime is \(D_0\) polylogarithmic, with the explicit valuation-panel cost if used.

## A panel-free relative norm cut

Take \(e=\sum_{\sigma^i\in H}Z^i\) for a subgroup \(H\subseteq\langle\sigma\rangle\) of order \(r\). Then \(e[h]=\operatorname{Norm}_{K/K^H}h\) and \(d\le2r\). Across the \(m\) split places over the Gaussian prime below \(P\), the array \(e[\delta]\) in additive notation is constant on \(H\)-cosets, with each value equal to the total valuation mass on that coset. The coset containing \(P\) has positive mass. If \(S_{\max}<m/r\), these coset totals cannot all equal one positive constant. Applying \(Q\) to the coset array therefore produces a nonzero array. In fact the only kernel of \(Q\) on this cyclic quotient is the constants, since \(2=\xi+\xi^b\) with \(|\xi|=1\) forces \(\xi=1\). Here \(S_{\max}=\max\{s:p^s\le B^m\}\) is computed from the original input.

Consequently \(2^A>(2B)^r\) rejects any covered chart asserting this relative norm is congruent to a root of unity, without listing valuation panels. For the index-two extension \(K/K^{\langle\sigma^{m/2}\rangle}\), the test is \(2^A>4B^2\) and \(p>B^2\) suffices for the mass cutoff.

## Exact comparison on a broad chart

Run `python3 experiments/native_multiplicative_ratio.py` with python-flint and SymPy. At \(n=16,p=65537,\omega=2\), the original word \(2-\zeta\) has energy five. Norm divisibility and \(p>4^8\) independently certify optimality. The admissible positive valuation mass is one.

Write \(\gamma=\sigma^4\), \(g_*=(1+2\zeta)/(1-2\zeta)\), and \(h_*=Q[g_*]\). The seven-bit chart is
\[
  h=h_*(1+16Q_{\mathrm{add}}w)\bmod128,
  \qquad Q_{\mathrm{add}}w=2w-\sigma(w)-\tau(w),
\]
where \(w\) has arbitrary odd-site coefficients modulo eight. Every ratio here is locally realized by \(g_*(1+16w)\). The exact base satisfies \(h_*\gamma(h_*)=1\), its Gaussian conjugate rank is all eight, and its reduction modulo 16 has no fixed nonidentity \(\sigma\)-shift and is no root of unity. Since \(\gamma(w)=-w\), the chart law \(h\gamma(h)\equiv1\bmod128\) holds on every generator. Integral normal form certifies exactly 1,048,576 ratios. The panel-free degree-four boundary excludes the whole chart at \(128>4\cdot5^2\).

At that same precision the earlier additive Gaussian-row certificate cannot exclude this chart. To see this, let \(r\) now denote the number of nonzero row coefficients. Remove common Gaussian p-content, which scales the divisibility lower bound and coefficient norm by the same factor. If a remaining coefficient is divisible by one of the Gaussian places above \(p\), its absolute value is at least \(\sqrt p\). The separate-term divisibility exponent \(E\) of the additive clearing is at most \(2r\), from the valuation sum of a term whose coefficient is a unit at the positive Gaussian place. The other orbit contributes zero. Thus \(128p^{2r/16}\) is below \(\sqrt p\,10^r\) for every such row. For all p-unit coefficients and \(r\ge2\), the exponent is \(2r\) minus the size of the union of the shifted two-pole supports. It is at most \(r\), and at most one for \(r=2\) because no nonidentity shift preserves the two poles. For \(r\ge3\), \(128p^{r/16}<r10^r\). For \(r=2\), the coefficient bound allows only two units or a unit and a Gaussian integer of absolute value \(\sqrt2\). The latter have unequal dyadic valuations and cannot cancel. Two units would force a fixed shift since the chart base is 1 modulo four, which the modulo-16 test excludes. For \(r=1\), the unit chart forces a coefficient divisible by 128, exceeding the measured bound. The replay checks the integer inequalities underlying this comparison.

The chart is a constructed control with genuinely different local ratios. There is no assertion that an arbitrary input produces a useful square-zero chart, or that every useful chart has a low-degree multiplicative boundary.
