# A nonrational shift for the rank-one trace decoder

Let \(K=\mathbb Q(\zeta_{2n})\), \(H=K^+\), \(d=n/2\) and \(\nu=\alpha N_{K/H}(I)\) be the Hermitian value ideal of an integral rank-one lattice, with squared determinant scale \(g=N(\nu)^{1/d}\). Write \(T>0\) for a rational trace cap, \(w\in\nu\) for a real-field shift, and \(\tau_\sigma=\sigma(w)/T\) for each embedding of \(H\). Put \(c=T/g\) or use any larger upper bound. The rational-shift method extends by averaging one finite log determinant. On the four-block acoustic example its published parameter choice fails at the determinant boundary. A different family below gives exact SVP beyond the unshifted bound using a provably nonrational shift. [Rank-one trace decoder](TRACE_BOUND_EXACT_SVP.md) · [Rational-shift theorem and notation](SHIFTED_TRACE_BOUND_EXACT_SVP.md)

## The finite certificate

Keep \(k=200000, a=62900, m=1600, s=k+a, L=k+m+1,\eta=1/200\). Let \(J\) be the \(L\)-dimensional real Jacobi matrix with diagonal \((2j+a+1)/s\), \(0\le j<L\), and off-diagonal \(\sqrt{j(j+a)}/s\) between rows \(j-1,j\). Set \(\phi(u)=\log|\det((u+i\eta)I-J)|\) and
\[
 F(c,\{\tau_\sigma\})=\log L+s+s\log(c/s)
 +\frac{1}{k+1}\sum_{j=0}^k\log(j!(j+a)!)
 +2m\left[\log c+\frac{\operatorname{mean}_\sigma\phi(\tau_\sigma)-m\log\eta}{k+1}\right].
\]
When \(c<2\) and this expression is strictly negative, the rank-one algorithm recovers all vectors through cap \(T\) with bounded error in quantum quasipolynomial time, given \(w\) and a certified strict bound. It is enough below to check the simpler input condition (1).

Indeed any totally positive value \(b\in\nu\) other than \(w\) has both \(N((b)/\nu)\ge1\) and \(N((b-w)/\nu)\ge1\). At embedding \(\sigma\), multiply the Laguerre input polynomial by \((x/s-\tau_\sigma)^m\). The local volume bound is \((e^{\phi(\tau_\sigma)}/\eta^m)^m\), by the same singular-value argument as for a rational shift. The denominator in the geometric mean of the evaluation bound is \(\operatorname{GM}(|\sigma(b-w)/T|)^m\ge c^{-m}\). Normalized determinants multiply as geometric means over embeddings, which yields the displayed \(F\). The polynomial module has a rational Gram: before taking normalized field traces its moments are factorials times polynomials in \(w/T\) with rational coefficients. No numerical rounding of \(w\) or its embeddings occurs in the algorithm. The exceptional value \(b=w\) is tested separately for positivity and mean trace. Apply the canonical filtration and factor the polynomial as in the rational-shift proof; dyadic norm completion applies to all surviving values since \(c<2\).

The [Arb replay](../code/experiments/nonrational_shift_laguerre.py) gives the following two-sided enclosures for the expression at a constant shift. Here \(c_0=\sqrt e\,(4/3)^{1/3}3^{-1/24}\).

| Upper bound on \(T/g\) | Shift 1 | Shift 2 |
| --- | ---: | ---: |
| \(c_0\) | \(-125.420455016043\) | \(1621.55307050820\) |
| \(1.7342\) | \(-11.6095280797274\) | \(1735.36399744451\) |

Each displayed value has error below \(4\cdot10^{-12}\). The tridiagonal calculation takes midpoint pivots with certified recurrence residual less than \(\delta=2^{-70}\), so their product is \(\det(A+E)\) for \(A=(u+i\eta)I-J\) and diagonal \(\|E\|\le\delta\). All singular values of \(A\) are at least \(\eta\); those of \(I+A^{-1}E\) lie in \([1-\delta/\eta,1+\delta/\eta]\). This encloses the true log determinant on both sides. The replay uses 112-bit ball arithmetic and bounds the factorial sum directly.

For real \(u\), each term of \(\phi'(u)=\sum_j(u-\lambda_j)/((u-\lambda_j)^2+\eta^2)\) has magnitude at most \(1/(2\eta)\). The Lipschitz constant of \(F\) in mean absolute shift is therefore at most \(mL/((k+1)\eta)<322561\). In particular the readily checkable conditions
\[
 T/g\le1.7342,\qquad \left(\operatorname{mean}_\sigma(\tau_\sigma-1)^2\right)^{1/2}\le1/30000                                           \tag{1}
\]
imply \(F<0\), by Cauchy–Schwarz and the margin at shift 1. The squared test is a rational trace. Given only \(T\), the B(c) algorithm on the canonical complex ideal \(\nu O_K\) at target \(T\) recovers \(w\) whenever (1) holds. This rank-one ideal is stable after normalization, with minimum normalized subdeterminant \(g\). The target distance is at most \(T/30000<0.49g\); the uniqueness guarantee applies. Test membership in \(H,\nu\) and (1) exactly before the shifted call. [Theorem B(c) and its uniqueness guarantee](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean)

Even a cap can be omitted for the following optimization promise. Suppose some real \(T_0\in[\mu,1.7342g]\) and \(w\in\nu\) satisfy the RMS test with bound \(10^{-5}\) at \(T_0\). Set \(Q=2^{20}\) and try positive caps \(T_j=\lfloor j(1.7342)g\rfloor/Q\), \(1\le j\le Q\), by integer root comparisons. Choose the first grid cap above or equal to \(T_0\), or the last one if all are smaller. The selected cap is at least \(\mu\) because \(\mu\) is integral. Its distance to \(T_0\) is at most \((1.7342g+1)/Q\le3T_0/Q\), using \(g\ge1\) and \(\mu\ge g\) by arithmetic-geometric mean. Rescaling the RMS deviation gives a bound \((10^{-5}+3/Q)/(1-3/Q)<1/30000\). Thus one grid call lists the entire first shell. Amplify the success probabilities over the fixed grid, test returned candidates in the original Gram and take the least nonzero energy.

## The physical shift in a four-block norm fold

For the [four-block nearest-neighbor fold](CRITICAL_BAND_NORM_FOLDING.md), the positive weight \(W\) generates the child's value ideal, and its trace cap is \(T=1/2\). Thus the supplied physical shift \(w=W\) has normalized conjugates \(2\sigma W\). The unfolded spectral weights are \(h_j=1-(2-A/B)/\lambda_j\) for odd \(j\bmod 2n\), with \(\lambda_j=4\sin^2(j\pi/(2n))\). Assume \(2B\cos(\pi/n)<A<2B\). The standard identity \(\sum_{j\text{ odd}\bmod 2n}\lambda_j^{-1}=n^2/4\) follows from the logarithmic derivative of the sine product, or from \(\sum_{k=0}^{n-1}\cot(x+k\pi/n)=n\cot(nx)\) by differentiating at \(x=\pi/(2n)\). Consequently \(\operatorname{mean}(1-h_j)=(2-A/B)n/4\le\pi^2/(4n)\). Each \(\sigma W\) is the product of four such entries in \((0,1]\). The fibers partition the embeddings, giving \(\operatorname{mean}|2\sigma W-2|\le8\operatorname{mean}(1-h_j)\le 2\pi^2/n\).

For every dyadic \(n\ge4096\), the expression \(F(c_0,\{2\sigma W\})\) is therefore greater than \(1621.55-322561\cdot20/4096>46\). It increases with \(c\). The fixed finite bound gives no extension above \(c_0\) on this physical shift at these degrees. This calculation assesses the specified majorant and parameters. The true multiplication volume, other auxiliary polynomial spaces or a different choice of shift may yield a better bound.

## An input family where the nonrational shift succeeds

Take \(n=64, p=44337281, P=(p,\zeta_{128}-3^{(p-1)/128}\bmod p)\), \(\beta=\zeta_{128}+\zeta_{128}^{-1}\), \(C=4p\), \(I=P^{-1}\), and \(\alpha=w=p(C+\beta)\). Its trace cap is \(T=pC=7863177945891844\). In the unweighted coefficient metric the vectors of \(O_K\) outside the signed monomials and zero have squared length at least two. The minimum outside \(O_K\) in \(P^{-1}\) is greater than two by the exact coset computation. All these vectors have weighted energy at least \(2p(C-2)>T\), while each signed monomial has weighted energy \(T\) since \(\operatorname{Tr}(\beta)=0\). The Gram is integral since \(pI\bar I\subset O_K\) and normalized dyadic traces of algebraic integers are integral. [Exact unweighted coset minimum](SHIFTED_TRACE_BOUND_EXACT_SVP.md)

Writing \(\mathfrak p=P\cap O_H\), we have \(\nu=p(C+\beta)\mathfrak p^{-1}\) and \(w\in\nu\). The new test sees RMS shift deviation at most \(2/C\). The replay encloses the exact ratio \(T/g=C(p/N_H(C+\beta))^{1/32}\) in \(1.7336504354367102\pm2\cdot10^{-17}\), strictly between \(c_0\) and \(1.7342\). Furthermore \(\nu\subset (C+\beta)O_H\) since \(p\mathfrak p^{-1}\) is integral. As \(O_H=\mathbb Z[\beta]\), the quotient by \(C+\beta\) is cyclic of order \(N_H(C+\beta)=|2T_{32}(-C/2)|\), where \(T_{32}\) is the Chebyshev polynomial. This order has 877 bits and exceeds \(2T\). Thus every positive rational cap in \(\nu\) is too large to meet \(B/g\le1.7342\). This example meets neither of the two earlier determinant-ratio tests.

Extend \(I\) and \(\alpha\) from this field along the standard dyadic tower. In the relative power basis the normalized trace metric is an orthogonal sum of copies of the original one. This preserves \(\mu,g,T\) and the shift distribution. The value ideal is the extension of \(\nu\) to the larger real field, by transitivity of relative ideal norms in this tower (equivalently by extending \(I\bar I\) and contracting from the CM field). Extension and contraction preserve the old ideal in rings of integers, so its rational intersection is unchanged. The same conclusions hold for arbitrary dyadic extensions of this example.

The unshifted asymptotic Laguerre bound already proved for rational \(u=a/k>0\) also allows a small improvement to the four-block exponent without any shift. Its limiting ratio is
\[
 c(u)=\sqrt e(1+u)^{(1-u)/2}u^{u^2/(2(1+u))}.
\]
The choice \(u=629/2000\) gives \(c(u)=1.73361051682307\ldots\), hence the four-block algorithm applies to every fixed \(\alpha<\log_2(2c(u))/8=0.2242224763220\ldots\). This is a parameter choice in the existing proof. Moreover \((\log c(u))''=\log(u)/(1+u)^3\). The derivative changes sign between \(0.31\) and \(0.32\), decreases up to 1, then increases to zero. The global maximum is in that interval. The tangent at \(629/2000\) has negative slope, and its value at \(0.31\) gives \(\max_u c(u)<1.733611\), verified in the same replay. The nonrational example exceeds even this optimized one-parameter asymptotic ratio.
