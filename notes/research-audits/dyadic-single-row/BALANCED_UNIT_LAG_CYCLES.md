# Complete cycle minimization from a direction with equal endpoint magnitudes

Alexander Kolpakov

For integer row vectors \(a,b\) on \(\mathbb Z^D\) with \(D\ge2\), with \(b=e_1^{\mathsf T}\), consider integer words \(w\) satisfying \(aw=Xbw\) on a signed cycle of dyadic length \(n\ge2\). The energy is the sum of the squared Euclidean lengths of all sites. In the [monic kernel](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md) take \(a=-(\gamma,c_1,\ldots,c_k)\). At fixed \(D\), **both \(\gamma=1\) and \(\gamma=-1\) admit polynomial bit time for arbitrary binary constant columns**, with all sites optimized jointly. An integer \(h\) with \(d=ah\ne0,\ bh=\epsilon d,\ \epsilon\in\{-1,1\}\) gives the more general cost
\[
                [1+n(d^2+\|h\|^2)]^{O(D)}\operatorname{poly}(\beta,n).
                \tag{1}
\]
The best such direction can be found in fixed-dimensional polynomial bit time by minimizing \(\|h\|^2+d^2\) over each of the two linear equalities, imposing \(ah\ge1\). One can find feasibility and initial heights by integer elimination, then use binary search and convex integer feasibility. For \(\gamma=\pm1\), \(h=e_1\) already has \(d^2+\|h\|^2=2\).

In the remaining case \(D=1\), the signed scalar recurrence has only the zero word since its shift has no real eigenvalue.

## A signed inverse with denominator two

On every legal cycle the sums of \((aw_i)^2\) and \((bw_i)^2\) agree. Thus the sum of the site energies with Gram
\[
                 G=I+(a^{\mathsf T}a-b^{\mathsf T}b)/2
\]
is exactly the physical energy. We have \(G\succeq I/2,\ G\succeq a^{\mathsf T}a/2,\ G\succeq b^{\mathsf T}b/2\). In particular both functionals have dual norm at most \(\sqrt2\) in this metric, regardless of the sizes of the coefficients of \(a\). Also \(\|h\|_G^2=\|h\|^2\).

Let \(\pi\) be \(G\)-orthogonal projection along \(h\), and \(P=\pi\mathbb Z^D\), a rational lattice of rank \(D-1\). Put \(\Delta=1-\epsilon X\). Its inverse on this signed cycle is
\[
                   \Delta^{-1}=\tfrac12\sum_{j=0}^{n-1}(\epsilon X)^j .
\]
For a legal word set \(z=\Delta^{-1}\pi w\); then every \(z_i\) belongs to \(P/2\), where \(P/2\) denotes the lattice of half-vectors of \(P\). The exact inverse on real sequences in the projected space is
\[
                   w=\Delta z+\frac{h}{d}(Xb-a)z .             \tag{2}
\]
Indeed \((a-Xb)h=d\Delta\), so (2) always satisfies the equality, and \(\pi w=\Delta z\). These equations determine the omitted component since \(\Delta\) is invertible. Consequently any sequence of half-vectors whose reconstructed \(w_i\) are integers gives a genuine physical word. The zero word has the unique parameter \(z=0\).

On \(P\) use the local form
\[
       g(z)=2\|z\|_G^2+\frac{\|h\|^2}{d^2}\big[(az)^2+(bz)^2\big].
\]
Compute its squared minimum \(\lambda\). A shortest local \(z_0=\pi p\) multiplied by \(d\) and placed on one site reconstructs to an integer word. The two sites have values \(dp-hap\) and \(-\epsilon dp+hbp\), up to the seam sign. Their total \(G\)-energy is \(d^2g(z_0)\) by orthogonality of \(z_0\) and \(h\). Thus \(\mu\le d^2\lambda\). The projections and this potential do not require any favorable basis of the full input.

At a winner,
\[
 \|z_i\|_G\le\tfrac12\sum_j\|\pi w_j\|_G\le\tfrac12\sqrt{n\mu},
 \qquad g(z_i)\le n(d^2+\|h\|^2)\lambda .
\]
The first inequality uses the signed inverse itself and the second uses the two dual bounds for \(a,b\). All per-site states therefore lie in a computable ball of the half-lattice, whose squared minimum is \(\lambda/4\). To enumerate it, take \(J=1+\lfloor4\sqrt{n(d^2+\|h\|^2)}\rfloor\); each coset modulo \(J(P/2)\) contains at most one ball point and can be tested by fixed-dimensional affine CVP. Projection, HNF, exact comparisons, and clearing the rational Gram denominators have polynomial bit cost. To use an ordinary Euclidean implementation, \(2G\) is a sum of integer squares since \(2I-b^{\mathsf T}b=\operatorname{diag}(1,2,\ldots,2)\). The extra two terms of \(g\) are likewise sums of squares after clearing a common scale.

For each edge from \(z'\) to \(z\) reconstruct
\[
                      w_i=z-\epsilon z'+h(bz'-az)/d .
\]
Keep it precisely when every coordinate is integral and charge its full squared physical norm. Minimize around the cycle with the preceding state at the seam negated and with a flag for a nonzero entry. Exact dynamic programming over the listed states has the price (1), handles ties, and recovers an attaining word. Enumerating the containing half-lattice does not relax an integrality or global-sign condition because (2) is checked at every edge.

## Parameters at the original arithmetic input

The equal-endpoint calculation handles instances missed by both one-sided tests. For example take \(\gamma=1,\ c=(p,pL+1)\), where \(p\) grows and \(L>3p^2\). For \(p'\in\mathbb Z^2\) the quantity \(\|p'\|^2+(c\cdot p')^2\) with \(c\cdot p'\ne0\) grows at least as a constant times \(p^2\): if both coordinates are smaller than \(p/2\), a nonzero second coordinate makes the reading larger than \(p\), and if that coordinate vanishes the reading is a multiple of \(p\). The reverse test using \(h\in\ker a,\ bh\ne0\) has the same large parameter here. Direction \(e_1\) gives the polynomial bound above on the complete cycle.

For the large-weight cyclic-numerator packing, a short endpoint direction would satisfy the packed constraint with the shifted argument replaced by \(\pm x_1\). More precisely, for an integer \(h\) with \(ah=\pm bh\), each actual residual is evaluated at that same choice of sign for the missing neighbor. Through the bounded-digit range all must vanish. In particular \((\lambda_1\mp1)x_1=0\bmod m\) (either sign is allowed). At an odd prime divisor of \(m\), \(\xi^n=-1\) and \(n\) is even, so \(\lambda_1\ne\pm1\). Thus \(m\mid x_1\). For \(\|h\|<m\) and the chosen \(W\), all digits are in range and \(bh=x_1\ne0\) is impossible. The polynomial unit-\(\gamma\) result leaves such general binary coefficients unresolved.

There is a direct check for searches over rotations of larger blocks of sites. Suppose integral vectors \(u,z_1,\dots,z_k\) on the block satisfy \(\gamma u+\sum c_jz_j=Tu\) for a real orthogonal \(T\), with \(u\ne0\). When \(Tu\) is parallel to \(u\), it equals \(\pm u\), and reading one nonzero coordinate gives the scalar direction used above. Otherwise choose coordinates \(i,l\) where \(D=u_i(Tu)_l-u_l(Tu)_i\ne0\). Put \(p_j=u_i(z_j)_l-u_l(z_j)_i\). Then \(c\cdot p=D\) because the term containing \(\gamma\) cancels. These are integers, and
\[
              \|p\|^2+D^2\le \|u\|^2\left(\|u\|^2+\sum_j\|z_j\|^2\right).
\]
Thus any block solution of small total squared norm already gives a scalar equal-endpoint direction or a small nonzero reading for the earlier shear. This uses the original integral site coordinates and permits \(T\) to depend on the input.

The [balanced-cycle replay](../../experiments/unit_lag_balanced_cycle.py) compared the transfer with independent saturated-kernel enumeration in six cases at degrees 2 and 4, with both signs and with zero, noncoprime and large constant columns. All six minima agreed, and all 52 kernel minimizers fit the proved window. With \(\gamma=-1,\ c=(2^{60}+37,2^{57}-9)\) there were eleven site states, eight minimizing words and squared grade \(12011\).
