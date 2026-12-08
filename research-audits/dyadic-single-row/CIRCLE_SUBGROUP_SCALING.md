# Exact scores on a subgroup of the phase circle

Alexander Kolpakov

Consider the exact graph quotient of a rational positive Gram matrix \(G\) on \(\mathbb Z^D\). In its supplied rooted graph coordinates \(N=D+1\), the map \(M:\mathbb Z^N\to\mathbb Z^D\) is surjective with kernel \(\mathbb Zh\). The graph metric \(H\), phase row \(\ell\), and positive scale \(\Delta\) satisfy
\[
 \min_{Mz=x}H[z-th]
   =G[x]+\Delta^2\operatorname{dist}(\ell x-t,\mathbb Z)^2 .
\]
Write \(\mu=\min_{x\ne0}G[x]\), and choose a rational grade unit \(\eta>0\) such that \(G[\mathbb Z^D]\subseteq\eta\mathbb Z\). The construction gives \(H\preceq2T^2I_N\) in these particular rooted coordinates. [Exact quotient and phase construction](EXACT_GRAPH_QUOTIENT_RADIX.md)

## Scoring a whole subgroup

For any positive integer \(m\) and rational \(t\), let \(F_m(t)\) be the least score of a physically nonzero word over the centers \(t+j/m\), \(0\le j<m\). Then
\[
\begin{aligned}
 F_m(t)
 &=\min_{x\ne0}\left\{G[x]+(\Delta/m)^2
             \operatorname{dist}(m\ell x-mt,\mathbb Z)^2\right\}\\
 &=m^{-2}\min_{\substack{y\in\mathbb Z^N\\
                      My\in m\mathbb Z^D\setminus\{0\}}} H[y-mth].       \tag{1}
\end{aligned}
\]
The first equality minimizes over all translates of \(\mathbb Z\) by \(j/m\). In the second, put \(y=mz-jh\). Conversely, if \(My=mx\), subtract \(m\) times an integer lift of \(x\). The remainder is an integer multiple of \(h\), and its coefficient can be reduced modulo \(m\) by changing the lift. An optimizer of the second problem projects to \(My/m\).

The subgroup here belongs to \(\mathbb R/\mathbb Z\). For the programmed \(q\)-grid and \(t\) on that grid, it lies entirely on the grid exactly when \(m\mid q\); otherwise its intersection has \(\gcd(m,q)\) centers. If the attained physical phase group has order \(q_0\mid q\), then \(m\ell\) has image of order \(q_0/\gcd(q_0,m)\). Multiplication by the mark on the odd grid is a unit automorphism and preserves each of these subgroups.

For every center,
\[
                  \mu\le F_m(t)\le\mu+\Delta^2/(4m^2).
\]
If \(\Delta^2/(4m^2)<\eta\), every optimizer projects to a source shortest word and \(\eta\lfloor F_m(t)/\eta\rfloor=\mu\). This gives an all-input reduction to a single exact subgroup query at any such spacing. Doubling \(m\) until the strict inequality holds gives a choice of polynomial bit length. Direct scoring takes \(m\) physically nonzero graph-CVP calls. Alternatively the unscaled domain is \(\mathbb Z^N+\mathbb Z h/m\), with vertical length \(\Delta/m\); the spacing bound applies to every graph superbase of this enlarged lattice. In particular for \(\mu/g>8/3\), \(g=(\det G)^{1/D}\), it cannot admit such a superbase at \((\Delta/m)^2<\mu\). [Physically nonzero graph-CVP](GRAPH_CVP_WITH_SYNDROMES.md) · [Spacing bound for all graph superbases](GRAPH_PRICE_PROGRESSION_LIFT.md#a-spacing-bound-for-all-graph-superbases)

## Price in the original graph coordinates

The second line of (1) retains the supplied graph, so one might apply its bounded-degree constrained-CVP list to the divisibility test there. Let \(y_0\) be any unrestricted \(H\)-closest integer word to \(mth\). Integer coordinate rounding and \(H\preceq2T^2 I_N\) give \(\|y_0-mth\|_H\le \sqrt2 T\sqrt N/2\). Every feasible \(y\) has \(\|y-mth\|_H\ge m\sqrt{\mu}\), by the real quotient inequality \(H[u]\ge G[Mu]\). Thus a rooted box of radius \(d\) about \(y_0\) can contain even one feasible point only if
\[
                d+\tfrac12\ \ge\ \frac{m\sqrt\mu}{\sqrt{2N}\,T}.         \tag{2}
\]
Every word in the degree-\(d\) universal graph list is in this box. The bound also rules out a degree-\(d\) separator that works only against cheaper disqualified words at an optimum. Indeed, if (2) fails, the tensor grid of \(d+1\) consecutive integers on each coordinate starting at a coordinatewise rounding of \(mth\) has energy strictly below \(m^2\mu\). Every grid point is disqualified. In characteristic zero or prime characteristic greater than \(d\), interpolation makes any polynomial of degree at most \(d\) vanishing on that grid identically zero. In smaller characteristic the grid already maps onto every prime-field coordinate vector. [Universal rooted-box list and its local separator criterion](GRAPH_CVP_WITH_SYNDROMES.md)

The lower bound is large even when \(\det G=1\). In the construction, \(H_0=I_N-\mathbf1\mathbf1^{\mathsf T}/(4N)\), \(P=(H_0^{-1})_{1:D,1:D}\), \(CPC^{\mathsf T}=G^{-1}\), and the first \(D\) columns \(A\) of \(M\) satisfy \(\|A/T-C\|\le2N/T\). Since \(P\preceq4I_D/3\) and \(G\preceq UI_D\), \(\sigma_{\min}(C)\ge\sqrt{3/(4U)}\). The stated \(T\ge 2^{14}N^2U^5\) gives \(\|C^{-1}(A/T-C)\|<1/2\). The last \(D\) columns of \(M\) have determinant one, so its signed maximal minors give the normalized kernel generator, and
\[
 \|h\|_2\ge |h_N|=|\det A|
       \ge (T/2)^D|\det C|=(T/2)^D/\sqrt{\det P}.
\]
Here \(\det P=1+D/(3N)<4/3\) by the rank-one inverse formula. Since \(\Delta=T\sqrt{H_0[h]}\ge(\sqrt3/2)T\|h\|_2\), at every spacing \(m>\Delta/(2\sqrt\eta)\) the right side of (2) is at least an absolute constant times \((T/2)^D\sqrt{\mu/(N\eta)}\). In particular \(\mu\ge\eta\) suffices. This concerns the actual list in the compiler's supplied graph chart, at every rational center. It holds even for the ordinary cube, for which the source minimum is known directly. Choosing one phase from other source information remains a separate operation.
