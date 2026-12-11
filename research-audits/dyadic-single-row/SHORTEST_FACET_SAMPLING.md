# How often does a random Voronoi facet reveal a shortest vector?

Alexander Kolpakov

Let $V$ be the Voronoi cell of the origin. A *shortest facet* is shared with the cell of a shortest nonzero lattice vector $v$. Each such vector gives a facet of positive area. At $v/2$ the distances to $0,v$ are $|v|/2$, whereas the squared distance to any other lattice point $w$ is $(|w|^2+|w-v|^2)/2-|v|^2/4\ge3|v|^2/4$.

**Theorem.** For every sufficiently large dyadic degree $n$, there are explicit, ordinarily orthogonally indecomposable, rank-one marked ideal lattices with a single signed shortest orbit of size $2n$. On each of them the probabilities of hitting any shortest facet satisfy the following bounds.

| Sampling law | Upper bound |
|---|---:|
| Haar-uniform metric direction followed to its first exit from $V$ | $\exp[-\Omega(n/\log n)]$ |
| Uniform volume in $V$, followed radially to its boundary (cone-volume measure) | $\exp[-\Omega(\sqrt{n/\log n})]$ |
| Uniform physical surface area on the boundary of $V$ | $\exp[-\Omega(\sqrt{n/\log n})]$ |

A quasipolynomial number of samples has vanishing probability of revealing a shortest vector by direct facet hits, even granting exact samples and exact identification of each hit facet. On this same family, an arithmetic algorithm recovers the complete shortest shell from the rational Gram and marked action in zero-error expected quantum $n^{O(\log n)}\operatorname{poly}(S)$ time, where $S$ is the written input length. [Family, acquisition and certificate](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md)

## The input family

In the coefficient chart of $R=\mathbb Z[\zeta_{2n}]$, normalized trace makes the power basis an ordinary orthonormal basis $e_1,\ldots,e_n$. Take the overideal $\Lambda=(HC)^{-1}$ in the “One visible factor” construction at cap $E=1$. Its minimum shell is $\{\pm e_i\}_{i=1}^n$, and multiplication by $\zeta_{2n}$ is the signed cycle. In this normalization $\mu=\lambda_1(\Lambda)^2=1$ and $g=(\det\Lambda)^{2/n}=(\det G)^{1/n}=\Theta(\log n/n)$. Here $\det\Lambda$ is covolume.

Indeed, in a conjugate pair of degree-16 fibers over a split prime $p\asymp(n/\log n)^4$, each fiber has $e=n/16$ positions. The first $t=\lceil p^{1/4}\rceil$ are absent on both sides. In the next $k=\lfloor e/(16\log_2 n)\rfloor$ paired positions one side is chosen, and in each remaining position both sides are present. The source specifies the constant in the prime range. A pole forces a nonzero Fourier sequence vanishing at $t$ consecutive positions. The Vandermonde determinant forces at least $t+1$ nonzero blocks, each costing at least $p^{-1/4}$. Every word through one is integral. The norm of $HC$ is $p^{2e-2t-k}$, giving $1/g=p^{2(2e-2t-k)/n}=\Theta(n/\log n)$. These statements hold for every one of the $2^k$ masks. [One visible factor](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md#one-visible-factor) · [Prime progression estimate of Thorner and Zaman, equation (3.2)](https://arxiv.org/pdf/2108.10878#page=7)

An ordinary orthogonal lattice decomposition would partition the unit axes, since a minimum can have only one nonzero component. They span the ambient space, so projection onto a summand is a zero-one coordinate mask preserving $\Lambda$. By the Chinese remainder theorem, $p\Lambda/pR$ is the whole split Fourier coordinate space on the occupied sites. In those coordinates the projection is cyclic convolution, because the diagonal negacyclic Fourier twist commutes with the coordinate mask. Applying it to each occupied delta vector shows that every shift of nonzero convolution coefficient preserves the occupied set. A nontrivial translation subgroup of the cyclic group of dyadic order contains the half-period. This shift negates each root and moves position zero in either chosen fiber to position $e/2$ of the same fiber. The former is absent and the latter is occupied, since $t+k<e/2$ eventually. Only shift zero can occur, so the coordinate projection is scalar modulo $p$, and its literal zero-one diagonal is trivial. [Coordinate projection proof for guarded ideals](../../CERTIFIED_SPLIT_TOWER_SVP.md)

## Uniform directions

The radial moment and Markov argument here is due to Interlocutor. It applies to any full-rank lattice of dimension $n\ge2$, squared minimum $\mu$ and number $s$ of shortest vectors. Let $U$ be a uniform unit vector and $r(U)$ its first-exit distance. With $\kappa_n$ the unit ball volume, polar integration gives
$$
 \mathbb E\,r(U)^n=r_{\rm eff}^n=\det\Lambda/\kappa_n.
$$
Hence $\Pr(r(U)>2r_{\rm eff})\le2^{-n}$. On the complementary event, a first hit on the facet of $v$ requires
$$
 \left\langle U,\frac{v}{|v|}\right\rangle
       =\frac{\sqrt\mu}{2r(U)}\ge\frac{\sqrt\mu}{4r_{\rm eff}}.
$$
For $0\le a<1$ the one-sided spherical cap with threshold $a$ has probability at most $(1-a^2)^{(n-1)/2}$. This follows by writing $U$ as a normalized standard Gaussian and conditioning on the other $n-1$ coordinates. For $a\ge1$ the probability is zero. Since $r_{\rm eff}^2=g\kappa_n^{-2/n}\asymp ng$, the union bound gives
$$
 \Pr(\text{shortest facet})\le2^{-n}+s\,e^{-c\mu/g}.
$$
Substitute $s=2n$ and $\mu/g=\Theta(n/\log n)$.

## Uniform cell volume and uniform surface area

Write $T=\max_{z\in V}|z|$ for the covering radius. The lattice $g^{-1/2}\Lambda$ has covolume one and is stable. Indeed, among the saturated sublattices of least log-covolume per rank there is a unique largest span, by the intersection-and-sum determinant inequality. This span is invariant under lattice isometries. The rational mark has irreducible polynomial $X^n+1$, so the span is the whole space and the minimum log-covolume per rank is zero. For stable lattices the covering radius is at most $\sqrt{3n}$ times the largest isotropic constant in dimensions up to $n$, which is bounded by an absolute constant. Rescaling gives
$$
                         T\le C\sqrt{ng}=O(\sqrt{\log n}).
$$
The earlier bound $4\sqrt n(\log n+10)$ on the stable covering radius also gives superquasipolynomial sampling cost. [Stability proof with the subdeterminant inequality](SHORTEST_PROFILE_TWISTED_BOX_COUNT.md) · [Regev and Stephens-Davidowitz, Theorems 6.2 and 6.7](https://arxiv.org/pdf/1611.05979#page=32) · [Klartag and Lehec, bounded isotropic constants](https://link.springer.com/article/10.1007/s00039-025-00718-w)

Let $X$ be uniform in $V$. Central symmetry gives zero mean. The signed cycle gives equal coordinate variances, so each is at most $T^2/n$. For a coordinate of standard deviation $\sigma$, the tail $F(t)=\Pr(X_i\ge t)$ is log-concave by Brunn–Minkowski applied to the halfspace cuts of $V$. Since $F(0)=1/2$ and $F(2\sigma)\le1/4$ by Chebyshev, log-concavity and symmetry give $\Pr(|X_i|\ge t)\le C_1 e^{-c_1t/\sigma}$ for all $t\ge0$.

The probability of $X\in V/2$ is $2^{-n}$. Outside $V/2$, $X$ lies more than halfway along the ray to the boundary. Every shortest facet here is in a hyperplane $x_i=\pm1/2$. Therefore
$$
 P_{\rm cone}(\text{shortest})
 \le 2^{-n}+\Pr(\max_i|X_i|\ge1/4)
 \le2^{-n}+C_1 n\exp(-c_2\sqrt n/T).
$$

For a facet $F$ of area $A_F$ and supporting-plane distance $h_F$ from the origin, its cone has volume $h_FA_F/n$. All facet heights lie in $[1/2,T]$, and shortest facets have height $1/2$. Consequently
$$
 P_{\rm area}(\text{shortest})
 =\frac{2P_{\rm cone}(\text{shortest})}
         {\mathbb E_{\rm cone}[1/h_F]}
 \le 2T\,P_{\rm cone}(\text{shortest}).
$$
The polynomial factors are absorbed in the stated bounds. Changes of written integral basis and common positive scaling preserve all three probabilities. A union bound also covers adaptive choices among the three laws when each new draw is conditionally distributed according to its chosen law. It leaves open selection of directions using the Gram matrix or previously discovered facets.

## Spectral weights chosen from the full Gram

At each trial choose a centered physical Gaussian whose covariance commutes with the signed cycle. The covariance can depend on the written input and previous history. Singular nonzero covariances are allowed. In ordinary written coordinates the condition is J C Jᵀ = C. More generally choose arbitrary nonnegative Fourier amplitudes jointly and then choose fresh independent uniform phases on the active planes.

There are n/2 inequivalent real Fourier rotation planes. A symmetric commuting covariance is scalar on each. Each physical coefficient axis projects to length √(2/n) on every plane. The jth coordinate of the normalized draw U has conditional law √(2/n) Σ aₖ cos(θₖ+φⱼₖ), with Σ aₖ² = 1. The uniform-circle moment is E exp(t cos θ) = Σ(t²/4)ʰ/(h!)² ≤ exp(t²/4). Independence and Chernoff on both tails give Pr(|Uⱼ| ≥ z | radii) ≤ 2 exp(−nz²/2).

A shortest-facet hit requires a coordinate of magnitude at least 1/(2T), where T is the covering radius at μ = 1. The conditional probability is at most 2n exp(−n/(8T²)), or exp(−Ω(n/log n)) on the family above. A union bound covers quasipolynomially many history-dependent redraws. Fresh independent phases conditional on the radii and history are essential. Random signed rotations of one shortest axis have scalar covariance and always hit a shortest facet.
