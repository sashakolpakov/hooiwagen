# Subexponential exact search under a sublinear spectral excess

Let $n\ge2$ be dyadic, $R=\mathbb Z[\zeta_{2n}]$, $N=rn$, and $pR^r\subseteq L\subseteq R^r$ in a marked power-basis chart. Fix $p,r$ and a bulk ratio $K\ge1$. The physical squared metric in that chart has positive Hermitian operator $H\succeq aI$ for some $a>0$. Use natural logarithms and count conjugate embeddings twice. Define

$$
 E=\sum_{\sigma}\log^+\!\frac{\lambda_{\max}(H_\sigma)}{Ka}.
$$

There are algorithms returning **the complete shortest shell and independent witnesses for all successive minima** with the following bit costs for input length $\beta$:

* In a supplied chart the deterministic classical cost is $\exp(O_{p,r,K}(E+\log N))\operatorname{poly}(\beta)$.
* For a hidden binary chart, with $K<(9+\sqrt{17})/8$ by a fixed margin, the expected zero-error quantum cost is $\exp(O_{r,K}(E+\log^2 N))\operatorname{poly}(\beta)$.

Neither $a$ nor $E$ is an input. For $E=o(n)$ the dimension-dependent factor in each bound is subexponential. The estimates give the sharper dependence when $E$ is too large for the earlier strict quasipolynomial regime. The geometric covering and hidden-chart acquisition come from [Few Exceptional Fourier Modes](../../../FEW_EXCEPTIONAL_FOURIER_MODES.md) and its [per-embedding proof](EXCEPTIONAL_SPECTRUM_AUDIT.md). The additional step is counting coordinate deviations as unordered magnitudes on specified coordinates. It applies to partial enumeration nodes as well as complete vectors.

## A binomial cap

On a fixed native lane, write $h_\sigma$ for the diagonal entry of $H_\sigma$ on that lane. Apply the real operator with Fourier weights $\sqrt{(h_\sigma/a-2K)_+}$ to the normalized sums of $k$ distinct unit axes, each divided by $\sqrt k$. The resulting ellipsoid has axes $b_i=\sqrt{K(t_i-2)}$ at $t_i=h_\sigma/(Ka)>2$. A maximal $1/2$-separated set covers it with diameter-one cells. Packing $1/4$-balls in the enlarged ellipsoid bounds their number by $2^{d'}\prod_i(1+4b_i)$ for $d'$ positive axes. Since $d'\log2\le E$ and $\log(1+4b_i)\le\log(1+4\sqrt K)+\frac12\log t_i$, the logarithmic covering number is at most $C_KE$, for instance with

$$ C_K=1+\log(16(1+K))/\log2. $$

If $\binom nk>\exp(C_KE)$, two sums share a cell. Their nonzero difference $x$ has ordinary squared length at most $2k$, and squared length after applying the displayed operator at most $k$. Thus $px\in L$ has physical energy at most $ap^2(4K+1)k$. Its $n$ rotations are independent since $X^n+1$ is irreducible. Applying this on each lane gives $N$ independent words through that cap.

For all $n\ge4$, choose $\eta_K>0$ small enough that $C_K\eta_K<(\log4)/4$. If $E\le\eta_Kn$, then $\binom n{n/4}\ge4^{n/4}>\exp(C_K E)$. Let $k$ be the least positive successful integer; it obeys $k\le n/4$. Minimality and the ratio of successive binomial coefficients give

$$
k\log(n/k)\le\log\binom nk\le C_K E+\log n .
$$

The upper bound holds also for $k=1$, since $\binom n0=1\le\exp(C_K E)$. The algorithm may try a dyadic $k'$ with $k\le k'<2k$ because the energy cap only increases. In particular $k'=O(k)$ and $k'\le n/2$.

## Counting every enumeration node

At a supplied or candidate native Gram $G_0$, find a dyadic $a_0$ satisfying $a_0\le\lambda_{\min}(G,G_0)<2a_0$ by rational inertia. At the true candidate $a<2a_0$. Use the squared physical cap $T=2a_0p^2(4K+1)k'$; a rational upper bound on $K$ is sufficient in the cap. For a supplied chart enumerate ordinary integer words through squared norm $T/a_0$, then check physical energy and lattice membership.

For a hidden binary input obtain candidate coefficient Grams and verified binary hull roots as in the [spectral audit](EXCEPTIONAL_SPECTRUM_AUDIT.md#certification-bit-cost-and-small-degrees). A root $w$ supplies an integral dual covector $G_0w/2$ of squared physical dual length at most $1/a_0$. On the true candidate these include all native coordinate covectors. Require $N$ independent verified duals; their integral span has physical dual containing $L$. Enumerate in this superlattice up to $T$ by exact Fincke–Pohst. The reversed dual basis has Gram–Schmidt lengths at least $\sqrt{a_0}$. At each node an integer displacement $j\ne0$ from the nearest-integer default contributes at least $a_0j^2/4$ to squared length. Thus the offsets in every feasible partial prefix have $\ell^1$ norm at most $4T/a_0$. The level and the signed offsets determine the prefix, including zero offsets. For ordinary coordinate enumeration the same conclusion follows from integrality and $\|z\|_1\le\|z\|_2^2$.

Put $L_0=\lceil4T/a_0\rceil=O_{p,K}(k')$. For $N$ coordinates the number of nonnegative magnitude vectors of sum at most $L_0$ equals $\binom{N+L_0}{L_0}$. Their signs contribute at most $2^{L_0}$ choices. For either enumeration the number of feasible nodes over all levels is at most

$$
(N+1)\,2^{L_0}\binom{N+L_0}{L_0}.
$$

Only feasible integer children need be generated: compute the endpoints of each remaining interval by integer squared comparisons. Their computation, including a failed or empty interval, costs polynomially many bit operations per visited node. Rational Gram–Schmidt, prefix centers, dual membership and input-coordinate conversion have polynomial bit lengths by minor bounds and the usual Gram–Schmidt coordinate bounds. [Fincke–Pohst implementation](../../../DUAL_ORBIT_TRACE_SVP.md#enumeration-with-a-single-known-probe)

Using $\binom{N+L_0}{L_0}\le[e(1+N/L_0)]^{L_0}$ and $N=rn$ for fixed $r$, the logarithm of the node bound is $O_{p,r,K}(\log N+k\log(n/k))=O_{p,r,K}(E+\log N)$. This estimate includes all unsuccessful branches. Filter for original membership and sort the resulting ball in the original metric. Accept only if its words have full ordinary rank. This certifies all requested outputs even on an incorrect candidate Gram or an incomplete quantum root list; the true colliding words prove acceptance at the successful scale. Storing or sorting the list costs at most this exponential bound times a polynomial factor.

## Hidden graph and unknown excess

For binary inputs fix graph parameters with strict slack for the clipped spectrum $[a,Ka]$. More precisely, choose $K'$ strictly between $K$ and the binary threshold, a fixed rational $0<\rho<1$, and a sufficiently fine relative mesh near $s=a\sqrt{K'}$. If $m_0$ bounds $\lambda/s+s/\lambda-2\rho$ on that clipped spectrum at a good mesh point, then $2m_0<\sqrt{1-\rho^2}$. Restoring the original eigenvalues raises the geometric mean of the embeddingwise maxima by at most $\exp(E/(n\sqrt{1-\rho^2}))$. This follows from the logarithmic derivative bound for $t+t^{-1}-2\rho$ in the [graph audit](EXCEPTIONAL_SPECTRUM_AUDIT.md#hidden-metric-acquisition). Reduce the fixed positive $\eta_K$ further until

$$
2m_0\exp(\eta_K/\sqrt{1-\rho^2})<\sqrt{1-\rho^2}.
$$

For $E\le\eta_Kn$ the true graph is therefore a canonical-filtration term at a good trial. Such a trial exists on a bounded rational mesh relative to $g=(\det G)^{1/N}$, since $a\le g\le p^2 K a\exp(E/n)$. The input-only search can use the fixed upper bound $\exp(\eta_K)$ in choosing the mesh. It does not require $E$, $a$, the exceptional eigenspaces, or colliding words. This [certified graph computation](../../../SCALAR_GRAPH_CODE_SVP.md#the-full-graph-occurs-in-the-canonical-filtration) costs expected zero-error $\exp(O_r(\log^2N))\operatorname{poly}(\beta)$ at fixed rank.

In a supplied chart, increase $k'$ dyadically and stop at the first certified full-rank ball. Every preceding scale has no larger node bound than the successful one. In the hidden case, first obtain the finite graph candidate list, then run one worker per dyadic $k'\le n$, with independent fresh root trials as needed. Each worker cycles through *every* candidate, bounding each root attempt by its quasipolynomial trial budget. A verified spanning dual set leads to the complete enumeration at that worker's cap. A rank-deficient physical ball cannot terminate the search. Give the workers equal shares of computation, allowing a long enumeration to be interrupted and resumed. The worker at the first dyadic scale at least $k$ has a constant probability of a complete root list on the true candidate in each round. Its expected work is at most a constant multiple of the round cost, including all false-candidate enumerations at that same scale. The other workers add only an $O(\log n)$ factor before its completion. In particular a failed quantum call at a small scale cannot cause an exponentially excessive next-scale search to block the correct worker. Every terminal output is exact.

For completeness, interleave one deterministic general-lattice computation with the preceding search. This handles $n=2$, other bounded degrees, and the unrestricted $E>\eta_K n$ range in $\exp(O(N))\operatorname{poly}(\beta)$ bit time. Compute all Voronoi-relevant vectors and sort by squared length. They contain every shortest vector, and greedy selection among them attains every successive minimum. Indeed, if $x\ne0$ is not relevant, its class modulo $2L$ contains a word $y\ne\pm x$ of no greater length, by Voronoi's parity criterion. The two lattice words $(x+y)/2,(x-y)/2$ are strictly shorter and sum to $x$. Thus at every squared threshold the relevant words up to that threshold span all words in the threshold ball. This also avoids having to list a potentially large ball through the last successive minimum on general input. For rational Gram input, rational LDL decomposition followed by writing each positive diagonal $b/c$ as a sum of polynomially many rational squares gives a rational Euclidean basis of the same rank: expand $bc$ in binary, express each odd power of two as two equal squares and divide each summand's base by $c$. [Micciancio–Voulgaris, Voronoi computation and parity criterion](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf)

Since rank $r$ is fixed, $E>\eta_Kn$ implies $N=O_{r,K}(E)$. In bounded initial degrees $N$ is bounded. These observations give the displayed excess-dependent costs for all $E$ while preserving the low-excess speedup. The fallback returns lattice minima and does not claim to identify a hidden coefficient metric when the graph gap can fail.

## Two-sided corollary, allowing small eigenvalues

Drop $H\succeq aI$. The same deterministic supplied-chart and expected zero-error hidden-binary bounds hold with

$$
E=E_{+,\mathrm{place}}+E_-,
\qquad
E_{+,\mathrm{place}}=\sum_\sigma\log^+\frac{\lambda_{\max}(H_\sigma)}{Ka},
\qquad
E_-=\sum_{i=1}^N\log^+\frac a{\lambda_i}.
$$

Here the lower excess uses **all ordinary real eigenvalues**. In particular the bounds apply to the sum $E_++E_-$ of [Fourier Excess Budget](../../../FOURIER_EXCESS_BUDGET.md). At fixed $p,r,K$ they are $\exp(O_{p,r,K}(E+\log N))\operatorname{poly}(\beta)$ in a supplied chart and $\exp(O_{r,K}(E+\log^2 N))\operatorname{poly}(\beta)$ for a hidden binary chart with the same fixed bulk margin. The dimension-dependent factors are subexponential whenever $E=o(n)$.

The lane collision uses only $E_{+,\mathrm{place}}$. It still supplies a cap $ap^2(4K+1)k$ and the binomial bound $k\log(n/k)\le C_KE_{+,\mathrm{place}}+\log n$ when $E\le\eta_K n$. The scale is now determined relative to $g=(\det G)^{1/N}$, since

$$
a e^{-E_-/N}\le g\le p^2 K a e^{E_{+,\mathrm{place}}/n}.
$$

Take a dyadic $\widehat g$ with $g\le\widehat g<2g$, and use $T=M\widehat g\,p^2(4K+1)k'$ for any fixed rational $M>e^{\eta_K}$. In the low-excess range this includes the collision cap at the successful dyadic $k'$, with $T/a=O_{p,K}(k')$. The least eigenvalue need no longer approximate $a$. Clipping low eigenvalues up to $a$ as well as high ones down to $Ka$ changes the logarithm of the graph geometric mean by at most $E/(n\sqrt{1-\rho^2})$. This uses the same derivative bound at both ends. Reducing $\eta_K$ preserves fixed slack, and the determinant inequalities provide the required bounded scale mesh.

In a verified coefficient frame, every prefix projection $P$ in coordinate-order enumeration has Schur Gram $S=(PH^{-1}P^{\mathsf T})^{-1}$. Eigenvalue interlacing for the principal submatrix gives $\sum_j\log^+(a/\lambda_j(S))\le E_-$. The [projected ellipsoid cover](../../../FOURIER_EXCESS_BUDGET.md#counting-the-actual-enumeration-nodes) covers it by at most $\exp[(1/2+\log6/\log2)E_-]$ translated balls of squared radius $3T/a$. In each nonempty translated ball, fix one integer point. The differences of all integer points from it have $\ell^1$ norm at most $L_1=\lfloor12T/a\rfloor$. Counting magnitudes and signs as above gives at most $2^{L_1}\binom{N+L_1}{L_1}$ points there. This argument holds for every orientation, center and depth, including partial assignments that will never give a lattice word. On the true candidate it bounds the logarithm of the complete node count by $O_{p,r,K}(E_-+E_{+,\mathrm{place}}+\log N)$ at the successful scale. Enumeration itself uses exact rational triangular systems, without constructing the projected covers.

For hidden inputs use the existing [binary hull frame recovery](../../../BINARY_HULL_FRAME_RECOVERY.md) and verify orthonormality in the candidate $G_0$ and the inclusions $2F\mathbb Z^N\subseteq L\subseteq F\mathbb Z^N$. On the true candidate any verified frame differs orthogonally from the native frame, so the physical spectrum in it is unchanged. The collision cap is intrinsic and the counting estimate holds in this frame. On a false candidate an individual enumeration may be much more expensive, even at the correct $k'$. Give **each pair of candidate and dyadic cap its own share of computation**, with bounded independent frame attempts and interruptible enumeration. No candidate can hold up the others. Accept only a completed original-membership-filtered physical ball of full rank; this certifies all requested outputs regardless of which frame passed. The successful pair therefore sets the claimed expected cost, with only logarithmic scheduling overhead. Interleave the same general Voronoi fallback for the bounded initial degrees and $E>\eta_K n$. Neither excess sum, the scale, nor any Fourier direction is supplied.
