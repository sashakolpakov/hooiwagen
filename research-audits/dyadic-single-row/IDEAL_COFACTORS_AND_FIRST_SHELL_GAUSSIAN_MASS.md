# Ideal cofactors and first-shell Gaussian mass

Let \(I\) be any fractional ideal of \(R=\mathbb Z[\zeta_{2n}]\) in dyadic degree \(n\). Give each complex embedding pair an arbitrary positive real weight, including the inverse squared sampling width. Write \(q_h\) for the weighted squared coefficient metric and take the centered discrete Gaussian proportional to \(\exp(-\pi q_h)\). For every nonzero \(x\in I\), define its squared normalized cofactor size by \(a=[I:xR]^{2/n}\). Uniformly over the weights the point probability is at most
\[
   U_n(a)=
   \begin{cases}
   \exp(-\pi a),&a\le n/(2\pi),\\
   (n/(2\pi e a))^{n/2},&a> n/(2\pi).
   \end{cases}
\]
Here the centered sampling metric may also be chosen as a function of the word itself. Every positive mark-invariant unary real metric has this form because the real representation splits into multiplicity-one rotation planes. The physical metric defining the first shell can differ from the sampling metric.

Indeed, with \(g=(\det\operatorname{Gram}_h(I))^{1/n}\), normalized trace and the embedding arithmetic-geometric mean inequality give \(q_h(x)\ge ga\). The coefficient power basis of \(R\) is orthonormal in the unweighted norm, so \(g=(NI)^{2/n}\operatorname{GM}(h)\). The origin and Poisson summation give total mass at least \(\max(1,g^{-n/2})\). Maximizing \(\exp(-\pi ga)\min(1,g^{n/2})\) over \(g>0\) proves the formula. For a center \(c\) satisfying \(\sqrt{q_h(c)}\le\varepsilon\sqrt{q_h(x)}\), \(0\le\varepsilon<1/2\), replace \(a\) in the bound by \((1-2\varepsilon)a\). In fact pairing opposite lattice points gives \(Z_h(c)\ge e^{-\pi q_h(c)}Z_h(0)\), and \(q_h(x-c)-q_h(c)\ge(1-2\varepsilon)q_h(x)\).

## Application to known physical first shells

On the canonical unitary split-prime windows fix the lower degree \(m>8(C_0+1)\) as in the construction, with \(u=p^{4/m}=\Theta_m(n^{1/2+1/(m+2)})\). Every physical shortest word is \(x=\zeta^j z\), with \(z\) shortest in a lower ideal \(D\) of norm \(p^2\). Since \(NI=1\), transitivity of field norms gives \(a=|N_{K_m/\mathbb Q} z|^{2/m}\ge u\). There are at most \((n/m)3^m\) such words by the fixed-dimensional packing bound. The entire first shell therefore has probability at most \((n/m)3^m e^{-\pi u}\) for all sufficiently large \(n\). The same family admits an input-only arithmetic computation of its complete shell. [Two-window construction and recovery](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md)

The visible-factor overideals with cap one have exactly \(2n\) signed roots as their first shell, and each cofactor size is \(a=\Theta(n/\log n)\). Thus their exact centered Gaussian first-shell probability, optimized over all commuting covariances, is at most \(\exp[-\Omega(n/\log n)]\). The earlier analysis of shortest Voronoi facets on this family addresses a different distribution. [Visible-factor construction](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md#one-visible-factor) · [Facet distributions](SHORTEST_FACET_SAMPLING.md)

One can choose history-dependent marked subideals \(T\subseteq I\) with \([I:T]^{2/n}\le C\). A word actually in \(T\) has new cofactor size at least \(a/C\), by index multiplicativity. For fixed \(C\) this preserves both asymptotic exponents. The valuation filters \(T=\pi^v I\) that contain first words have \(v<n/2\), hence \([I:T]^{2/n}<2\). A union bound charges every adaptive draw until the first hit. These estimates concern the exact sampling law. A routine that prepares a separately normalized nonzero affine port or computes its tiny mass to relative accuracy requires its own analysis.

## A binary class containing a shortest word

There is a complementary positive concentration estimate. In an integral positive definite lattice of ordinary dimension \(N\), let \(x\) be shortest of squared grade \(\mu\). In its binary class \(x+2L\), every \(y\ne\pm x\) has grade at least \(3\mu\), since both \((x+y)/2,(x-y)/2\) are nonzero lattice words. At inverse temperature \(t\) use weights \(e^{-t q}\). The number of lattice words of exact integral grade \(j\) is at most \(\binom{N+2j}{2j}\le(N+1)^{2j}\). For each word \(w\) on that sphere the degree-\(2j\) polynomial \(\prod_{k=-j}^{j-1}(\langle w,z\rangle-k)\) is nonzero there precisely at \(z=w\). Independence of the resulting restrictions gives the dimension bound.

Putting \(A=(N+1)^2\), the ratio of the entire unwanted mass to the mass of even one desired representative is at most
\[
            e^{t\mu}(Ae^{-t})^{3\mu}/(1-Ae^{-t})
\]
when \(Ae^{-t}<1\). The same bound applies after intersection with any affine normalization that retains \(x\). For \(t\ge6\log(N+1)+2\) this ratio is at most \(2 e^{-4\mu}(N+1)^{-6\mu}\). Thus a supplied binary class with one first word admits a highly concentrated conditional law. Acquiring such a class and sampling that conditional law efficiently are distinct operations, and the point-mass estimate above does not price them.
