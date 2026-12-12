# The sharp determinant exponent for an exact binary descent chain

Let \(K=\mathbb Q(\zeta_{2n})\) with \(n\ge2\) dyadic. Write \(\mu\) for the minimum squared length of a rank-one integral cyclotomic lattice of Gram matrix \(G\), and write \(g=(\det G)^{1/n}\). Suppose the lattice admits a complete chain of the exact ideal extensions and metric inequalities in the binary descent theorem, ending at \(\mathbb Q(i)\). The algorithm recognizes such a chain and returns every shortest vector in bounded-error quantum \(n^{O(\log n)}\operatorname{poly}(\ell)\) time on input of bit length \(\ell\). [Recognition and complexity theorem](RECURSIVE_NEAR_ISOMETRY.md)

**Theorem.** Every such lattice satisfies
\[
       \frac{\mu}{g}\le (n/2)^\delta,
       \qquad \delta=\log_2(2/\sqrt3)=0.207518749639\ldots .
\]
There is an explicit family of integral indecomposable lattices on \(O_K\), of polynomial bit length in \(n\), with a complete chain and \(\mu/g=\Theta(n^\delta)\).

## The determinant change at one edge

For a binary edge let \(F=\mathbb Q(\zeta^2)\), let \(\tau\zeta=-\zeta\), and set \(d=[K:\mathbb Q]\) at this node. In a successful chart the parent ideal is \(wA O_K\) for some fractional \(O_F\)-ideal \(A\). In coordinates divided by \(w\) its weight is \(\beta=\alpha w\bar w\), and the child on \(A\) has weight \(\beta_0=(\beta+\tau\beta)/2\). Denote by \(\mathrm{GM}_K\) and \(\mathrm{GM}_F\) geometric means over the corresponding embeddings. The Gram determinant scales are
\[
  g_K=N_F(A)^{2/[F:\mathbb Q]}\mathrm{GM}_K(\beta),
  \qquad
  g_F=N_F(A)^{2/[F:\mathbb Q]}\mathrm{GM}_F(\beta_0).
\]
Indeed the unit ideal has coefficient covolume one, extending \(A\) squares its absolute ideal norm, and multiplication of the metric by a field weight multiplies its determinant by the field norm of that weight. These formulas apply to fractional ideals as well.

The chart condition \(2\beta\ge\beta_0\) holds also after applying \(\tau\). For a pair of extensions of an embedding of \(F\), the ratios \(z=\beta/\beta_0\) and \(2-z=(\tau\beta)/\beta_0\) therefore belong to \([1/2,3/2]\). Their product is at least \(3/4\), giving
\[
   \frac{g_F}{g_K}
   =\mathrm{GM}_F\!\left(\frac{\beta_0}{\sqrt{\beta\tau\beta}}\right)
   \le \frac{2}{\sqrt3}.
\]
Here the square root is taken at each positive embedding. The minimum is preserved because a single occupied child block has its child cost, and a two-block vector costs strictly more than the child minimum. A fractional Gaussian ideal with an invariant metric has \(\mu/g=1\). Multiplying the one-edge bounds along the \(\log_2(n/2)\) edges proves the upper bound. [Minimum-preserving edge](NEAR_ISOMETRY_TOWER.md)

## Polynomial-size weights approaching the bound

Put \(d_j=2^{j+1}\), \(K_j=\mathbb Q(\zeta_j)\), where \(\zeta_j\) has order \(2d_j\) and \(\zeta_j^2=\zeta_{j-1}\). Start with \(\alpha_0=1\) on \(\mathbb Z[i]\). For \(d=d_j\), \(j\ge1\), set
\[
 x_j=(\zeta_j+\zeta_j^{-1})/2,\qquad
 T(x)=(3x-x^3)/2 .
\]
Choose the smallest integer \(k_d\) with \(T^{\circ k_d}(1/d)\ge1-d^{-2}\), where the superscript denotes iteration. Set \(s_j=T^{\circ k_d}(x_j)\), \(f_j=2+s_j\), and \(\alpha_j=\alpha_{j-1} f_j\) on \(O_{K_j}\).

At any embedding, \(x_j\) equals \(\cos(a\pi/d)\) with \(a\) odd. Its absolute value is at least \(\sin(\pi/d)\ge 1/d\) and strictly below one. The odd map \(T\) is increasing on \([-1,1]\), preserves the sign and maps the open interval into itself. Consequently
\[
       \tau s_j=-s_j,qquad 1-d^{-2}\le|\sigma s_j|<1
       \quad\text{at every embedding }\sigma.
\]
The iteration count is at most \(8\log_2 d\). While \(0<y\le1/2\), one has \(T(y)\ge(4/3)y\), so the first \(3\log_2 d\) iterations suffice to reach at least \(1/2\). Thereafter \(1-T(y)=(1-y)^2(2+y)/2\le(3/4)(1-y)\). A further \(5\log_2 d\) iterations suffice since \((3/4)^5<1/4\).

In the chart \(w=1\) the relative mean of \(\alpha_j\) is \(2\alpha_{j-1}\), and the pointwise condition holds since \(f_j>1\). The distortion ratios \((2+s_j)/(2-s_j)\) are reciprocal on each pair of places and are between \(1/3\) and three. Each pair has mean at most \(5/3<17/10\), as required for recognition. Scaling a child metric by two preserves every remaining chart. The unscaled minimum is \(2^j\), attained exactly on the signed monomials, by induction from the Gaussian unit shell.

The paired factors in the geometric mean of \(f_j\) are \(4-s_j^2\). If \(R_j=\mu_j/g_j\) in the chosen unscaled metric, then
\[
 \frac{2}{\sqrt3}\left(1+\frac{2}{3d_j^2}\right)^{-1/2}
 \le \frac{R_j}{R_{j-1}}=\frac{2}{\mathrm{GM}_{K_j}(f_j)}
 \le\frac{2}{\sqrt3}.
\]
The product of the left-hand correction factors has positive limit since \(\sum_j d_j^{-2}<\infty\). Thus \(R_j=\Theta(d_j^\delta)\).

To obtain an integral input, if \(2^{e_t} T^{\circ t}(x_j)\in O_{K_j}\) then \(e_{t+1}=3e_t+1\) suffices. With \(e_0=1\) this gives \(e_t=(3^{t+1}-1)/2\). Hence \(E=\sum_{j\le J} e_{k_{d_j}}\) is polynomial in the final degree \(n=d_J\). The comparison defining \(k_d\) also uses rational numbers of polynomial bit length, since the starting denominator is \(d\) and its bit length at most triples plus a constant per step. Give the final lattice weight \(2^E\alpha_J\). It is a totally positive algebraic integer. Its coefficient Gram entries are integers, because normalized trace on this cyclotomic ring extracts the constant power-basis coefficient. Their absolute values are at most \(2^E 3^J\), since every conjugate of each factor has size at most three. The scalar action is a signed cyclic shift, and the Gram and action have polynomial total bit length. The common scale preserves the ratio and all recognition conditions. If the weights may depend on the final degree \(n\), replace the target \(1-d^{-2}\) by \(1-n^{-2}\) at every level. The iteration bound becomes \(3\log_2 d+5\log_2 n\), so the final bit length stays polynomial. The total correction is at least \((1+2/(3n^2))^{-\log_2(n/2)/2}=1-o(1)\). This variant attains \((1-o(1))(n/2)^\delta\).

For \(J\ge1\), consecutive power-basis vectors are shortest vectors with positive pairing. In the unscaled metric that pairing is \(\operatorname{av}_{K_J}(\alpha_{J-1}(2+s_J)x_J)\). The contribution from \(2x_J\) cancels under \(\tau\), while \(s_J x_J\) is strictly positive at every embedding. In an orthogonal decomposition every shortest vector belongs to one summand. The nonorthogonal consecutive rotations must lie in the same summand, and together they span the space. This proves indecomposability.

The finite replay constructs the exact integral sign numerators and weights at degrees 4, 8 and 16. Integer resultants certify the two determinant inequalities at each edge. It also checks the scaled diagonal and positivity of the adjacent pairing. [Exact resultant replay](../code/experiments/sharp_binary_near_isometry.py)
