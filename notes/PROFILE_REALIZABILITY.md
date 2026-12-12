# What survives repeated artificial symmetry cuts?

Artificial symmetries give exact search-space reductions before a shortest vector is known. Two questions govern the cost. Can a cut remove a region while retaining a minimum? After accumulating the cuts, how many candidates still require an integral realization test?

## A single-sided cut in the original vector space

Given any nonzero lattice vector $v$, record it as an incumbent candidate. The map $x\mapsto v-x$ is a lattice involution. A minimum $x$ distinct from $v$ and $-v$ satisfies $q(x)\le q(x-v)$ and $q(x)\le q(x+v)$, since both competitors are nonzero. Hence we may keep the incumbent and impose the convex strip
$$
 |\langle x,v\rangle_G|\le q(v)/2.
$$
Every additional $v$ gives two linear inequalities on the same unknown $x$. A violation at an integral trial gives a strictly shorter vector when the competitor is nonzero. The zero competitor identifies a signed copy of the recorded candidate.

The intersection over *all* $v$ is the Voronoi cell of zero. Its interior contains every $z$ with $q(z)<\mu(L)/4$. For example, on a coefficient prime ideal with $\mu(I)>4$, the physical unit vector $e_0$ is in this interior and fails the ideal congruence. It even satisfies $z_0\ge1$ and $|z_j|\le z_0$, a chamber that retains a signed rotation of every nonzero integral word. Thus a point can pass every such strip after this symmetry-breaking choice. The degree-64 example shows how integral splits and a modular certificate can resolve the remaining search. [Artificial splits and exact replay](ARTIFICIAL_SYMMETRY_CUTS.md)

## How many integral profiles survive?

Let $n$ be a power of two, $\zeta=\zeta_{2n}$, $K=\mathbb Q(\zeta)$ and $R=\mathbb Z[\zeta]$, with squared coefficient norm $q$. Write $K^+$ and $R^+$ for their real parts and $\mu(I)$ for the minimum nonzero squared length in an ideal $I$. Put $P=2^{n/4}$. Take a split prime $P\le p<2P$, a root $\omega$ of order $2n$ modulo $p$, and $I=(p,\zeta-\omega)$. Write $d=n/2-1$ and $s_j=\omega^j+\omega^{-j}$.

For every $E=\Theta(n)$, the exact integral span of the orbit profiles, sliced at energy $E$, contains at least
$$
 \frac{1}{4p}\left(\frac{E}{10\sqrt{n\log n}}\right)^d
 =\exp\big((1/4-o(1))n\log n\big)
$$
distinct profiles $h=E+\sum_{j=1}^d c_j(\zeta^j+\zeta^{-j})$ satisfying
$$
 E/2\le \tau h\le 3E/2\quad\text{for every embedding }\tau,\qquad
 \|c\|_1\le {E\choose 2}.
$$
Here $E$ is integral and logarithms are natural. Almost every prime in this interval and progression has $\mu(I)=\Theta(n)$. At $E=\mu(I)$ the number of actual vectors is at most $3^n$, by packing disjoint open balls of radius $\sqrt{\mu}/2$ in a ball of radius $3\sqrt{\mu}/2$. Thus even at the true minimum all but a vanishing fraction of the displayed candidates fail realization. At any $E=\Theta(n)$ below $\mu(I)$, all of them fail. An exact search can bypass this count only if it avoids testing these candidates individually.

**The integral span.** Set $T=I\bar I$. The integer span of $f\bar f$ over all $f\in I$ is $T^+=T\cap K^+$. It contains $p^2R^+$ by taking norms of $p$ and $p(1+\zeta^j)$ and subtracting the two diagonal terms, since $1$ and $\zeta^j+\zeta^{-j}$ for $1\le j<n/2$ are a basis of $R^+$. Modulo $p^2$ the ring splits into $n$ copies of $\mathbb Z/p^2$. Conjugation pairs the lifted roots. A real element of $T$ has the same value on paired roots and is divisible by $p$ on the prescribed pair. Give $f$ the desired value on one member and 1 on the other, choosing the prescribed root for the divisible value. CRT gives $f\in I$ with the requested norm modulo $p^2$. For the matrix profile, if $M_f$ denotes coefficient multiplication, its columns are the scalar rotations of $f$, so the orbit sum is $M_fM_f^{\mathsf T}=M_{f\bar f}$. Its first column recovers $f\bar f$.

Consequently the exact span slice is $E+s\cdot c=0\bmod p$, an affine translate of the index-$p$ lattice $H=\ker(s\cdot-)\subset\mathbb Z^d$ for $n>2$.

**Gaussian mass and tails.** Use physical coefficient metrics first. The ideal $T^*$ is semistable with normalized determinant $p^{-2/n}$ because a proper first destabilizing rational subspace would be invariant under the irreducible root action. [Rank-one semistability](HN_LINE_EXPOSURE.md)

The dual of the real shortening $T^+$ is the real orthogonal projection of $T^*$. Twice this projection lies in $T^*$ by conjugation, so its sublattices have normalized determinant at least $g=p^{-2/n}/2$. Project this dual once more, off the scalar axis, to dualize the trace-zero shortening. The projection kernel contains the scalar unit vector $1$, hence has spacing at most 1. Lifting a rank-$j$ sublattice of the image together with this kernel shows that its covolume is at least $g^{j+1}\ge g^{2j}$. The physical trace-zero coordinates have scale $\sqrt 2$ relative to standard $c$-coordinates, hence $\operatorname{nd}_{\min}(H^*)\ge\sqrt 2\,g^2$ in the latter coordinates.

The reverse Minkowski theorem bounds the nonzero dual mass at exponent $-\pi\sigma^2\|\cdot\|^2$ by $1/2$ once $\sigma\ge 10(\log d+2)/(\sqrt2\,g^2)$. Our $\sigma=E/(10\sqrt{n\log n})$ exceeds this eventually. [Regev and Stephens-Davidowitz](https://annals.math.princeton.edu/2024/199-1/p01)

Poisson summation bounds the Gaussian mass of every real translate of $H$ between $\sigma^d/(2p)$ and $3\sigma^d/(2p)$. Completing the square in the moment generating function therefore gives
$$
 \Pr(|\langle v,c\rangle|>u)\le6\exp[-\pi u^2/(\sigma^2\|v\|^2)]
$$
on the required affine translate. Each embedding deviation $\tau h-E$ uses a real row of norm at most $2\sqrt d$. Use $u=E/2$ there, and $u=\sigma\sqrt{\log n}$ on every coordinate. A union bound gives both events with probability at least $1/2$ for large $n$. The coordinate bound yields $dE/(10\sqrt n)\le{E\choose2}$. Each point contributes Gaussian mass at most 1, which proves the count.

**Every scalar comparison passes.** The positive multiplication matrix $M_h$ has diagonal $E$ and $M_h\succeq(E/2)\mathrm{Id}$. Any nonzero integral word $a$ either has $q(a)\ge2$ or is a signed coefficient unit. The first case gives $a^{\mathsf T}M_h a\ge E$. The second gives equality. This is precisely the scalar-minimality test $\operatorname{Tr}(h a\bar a)/n\ge E$.

**Stronger comparisons on almost every prime.** We prove that every nonintegral $y\in I^*$ has $q(y)>(\log n)/(8\pi^2)$ on almost every prime in the progression. All choices of $\omega$ are equivalent under coefficient isometries. Siegel–Walfisz gives $\gg P/n^2$ split primes in the interval. Each nonzero $f\in R$ of $q(f)\le n$ can vanish at a root for only $O(\log n)$ interval primes, since the absolute value of its nonzero field norm is at most $n^{n/2}$. The count of $q(f)\le n/64$ is at most
$$
 128^{n/64}\left(1+2(1/128)/(1-128^{-3})\right)^n<2^{0.14n}.
$$
Hence almost every prime has $\mu(I)>n/64$. Two colliding binary words give $\mu(I)\le n$. [Prime count and native minimum estimates](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

Independently draw the coefficients of $f$ with probabilities $3/4,1/8,1/8$ for $0,1,-1$. The prime-divisor bound gives $\mathbb E_p[p\,\Pr_f(f\in I)]=O(n^2\log n)+2P(3/4)^n$. Fix a prime with $\mu(I)>n/64$ and suppose $y\in I^*\setminus R$ has squared length at most $C$. Put $k=\lfloor\sqrt n\rfloor$. Multiplication $z\mapsto zy\bmod R$ has kernel $\bar I$, since $I^*=(\bar I)^{-1}$ and its quotient by $R$ is simple of order $p$. Signed weight-$k$ words give distinct characters because their differences have squared length at most $4k<\mu(\bar I)$. Averaging over the signs gives $\mathbb E_z q(zy)=kq(y)$, by orthogonality of independent signs and isometry of monomial shifts. Thus at least half of the $2^k{n\choose k}$ characters have representatives of squared length at most $2kC$.

The characteristic function of $f$ at such a representative is a product of $(3+\cos(2\pi u))/4$, each factor at least $\exp(-\pi^2\operatorname{dist}(u,\mathbb Z)^2)$ by $1-\cos(2\pi u)\le2\pi^2\operatorname{dist}(u,\mathbb Z)^2$ and $\log(1-v)\ge-2v$ for $v\le1/2$. All character terms are nonnegative. Character orthogonality yields
$$
 p\,\Pr_f(f\in I)\ \ge\ 2^{k-1}{n\choose k}\exp(-2\pi^2 kC).
$$
For $C=(\log n)/(8\pi^2)$ the bound is $\exp(\Omega(\sqrt n\log n))$, so Markov's inequality proves the claimed exceptional fraction tends to zero.

Now set $X=M_h/n$, of trace $E$. Every injective additive endomorphism $A:I\to I$ has $n$ nonzero physical rows, each belonging to $I^*$ since $I\subset\mathbb Z^n$. Each integral row passes the scalar test, and each fractional row contributes at least $(E/2)q(y)\ge E$ for sufficiently large $n$. Consequently $\operatorname{tr}(A^{\mathsf T}AX)\ge E$ simultaneously for every such $A$.

This conclusion also holds for nonzero endomorphisms over several lower conductor fields, including singular projections. Let $b$ be a power of two with $b^2\le (\log n)/(16\pi^2)$, $F=\mathbb Q(\zeta^b)$, and $\mathcal G=\operatorname{Gal}(K/F)$. Every $F$-linear map has a unique expression $A=\sum_{\tau\in\mathcal G} M_{a_\tau}\tau$. This follows by evaluating on $1,\zeta,\ldots,\zeta^{b-1}$ and inverting the Vandermonde matrix. Put $\lambda_\tau=\tau(\zeta)/\zeta$. These ratios run over the $b$-th roots of unity. Each term in
$$
 b M_{a_\tau}\tau
 =\sum_{j=0}^{b-1}M_{\lambda_\tau^j}M_{\zeta^j} A M_{\zeta^{-j}}
$$
preserves $I$ if $A$ does. Thus $b a_\tau\in I(\tau I)^{-1}$. For $\tau\ne1$ the primes $I,\tau I$ are distinct. A nonzero integral $b a_\tau$ is then in $I$, and a fractional one lies in $(\tau I)^{-1}$, isometric to $I^*$. In either case $q(b a_\tau)>2b^2$ for sufficiently large good primes. In the unitary embedding chart distinct automorphisms permute the embeddings with disjoint matrix supports, so $\|A\|_{\mathrm{Frob}}^2/n=\sum_\tau q(a_\tau)$. A nonidentity component therefore gives $\operatorname{tr}(A^{\mathsf T}AX)\ge E\|A\|_{\mathrm{Frob}}^2/(2n)>E$. With only the identity component the multiplier belongs to $R$ and the scalar test applies.

The normalized-column argument extends this conclusion to $b\le(\log n)/(8\pi^2)$. For every nonzero proper-rank map it gives $\|A\|_{\rm Frob}^2/n\ge\min\{2\delta/b,(b-1)\mu(I)/b^2\}$, where $\delta$ is the least squared length of a nonintegral dual vector. Both terms exceed two for large good primes in the stated range. Thus $X\succeq(E/2n)\mathrm{Id}$ implies $\operatorname{tr}(A^{\mathsf T}AX)>E$. Full-rank maps satisfy the preceding injective comparison. These profiles consequently survive comparisons and compositions on the original lattice across $\log_2\log n-O(1)$ nested conductor levels. Every map from an earlier level is linear over the smallest field used. Child lattices with extra membership constraints require a separate argument. [Trace bound and constructive extraction](ARTIFICIAL_SYMMETRY_CUTS.md#what-a-lower-field-map-reveals-about-a-native-shortest-vector)

Arbitrary singular additive maps require a nonvanishing condition for each vector being tested. For example $A=u e_i^{\mathsf T}$ for a shortest $u\in I$ gives $\operatorname{tr}(A^{\mathsf T}AX)=\mu(I)E/n$, which is less than $E$ whenever $\mu(I)<n$. The map kills every vector with zero $i$-th coordinate. The proved obstruction concerns the profile-span, positivity, coefficient and comparison tests above. A method can still use additional constraints on the original vectors or certify many infeasible profiles in one step.

## Recovering the vector from ordinary autocorrelations

Let $P(Z)=\sum_{j=0}^{N-1}x_jZ^j$ be an integer word of energy $E=\sum_jx_j^2>0$. Its ordinary autocorrelations $a_k=\sum_{j=0}^{N-1-k}x_jx_{j+k}$ determine

$$
A(Z)=E+\sum_{k\ge1}a_k(Z^k+Z^{-k})=P(Z)P(Z^{-1}).
$$

From these data **all** compatible words of length $N$ can be recovered in $E^{4/3}\operatorname{poly}(N,\text{input bits})$ bit operations. Trim zero endpoints, and let $D$ be the largest positive lag with nonzero coefficient, or zero for a constant profile. Factor $Z^D A(Z)$ over the integers, taking primitive factors up to sign. The absolute content must be a square. Each self-reciprocal irreducible must occur to an even power, of which $P$ receives half. A pair of distinct reciprocal irreducibles must have matching multiplicity $e_i$ in the product. Assign any $0\le j_i\le e_i$ copies of the first and $e_i-j_i$ of the other to $P$. Use the square root of the content and check the product exactly to handle signs. Restore both global signs and all monomial shifts that fit the requested word length. This covers constants and repeated factors. [Polynomial-time rational factorization](https://doi.org/10.1007/BF01457454)

Write $M(P)$ for Mahler measure. Jensen's inequality on the unit circle and Parseval give $M(P)\le\sqrt E$. Each primitive, nonreciprocal irreducible factor after trimming has measure at least the real root $\theta>13/10$ of $Z^3-Z-1$. For a monic factor this is Smyth's theorem, and a nonmonic factor of positive leading coefficient at least two already has measure at least two. By multiplicativity, $\theta^{\sum_i e_i}\le M(P)$. The number $N_0=\prod_i(e_i+1)$ of choices obeys $N_0^3\le E^4$, since $2^3<(13/10)^8$ and $N_0\le2^{\sum_i e_i}$. This integer check can reject incompatible input before enumerating any choices. Intermediate factor coefficients have polynomial bit length by the usual factor bound. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Author's statement and measure conventions](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf)

For a length-$n$ negacyclic word its ring profile $h=P(\zeta)\overline{P(\zeta)}$ supplies $c_j=a_j-a_{n-j}$ for $1\le j<n/2$. If a signed cyclic shift of the word has support in an interval of width $D<n/2$ (last exponent minus first), then after moving that interval to start at zero, $a_j=c_j$ for $1\le j<n/2$ and the other lags vanish. Signed negacyclic rotations preserve $h$. One may also try every odd Galois exponent, transform the profile, then apply the inverse automorphism to each recovered word and check the original ideal. If $D\le n/2+t$, there are at most $t+1$ missing high lags, beginning at $n/2$. Each has absolute value at most $E$ by Cauchy–Schwarz. Trying $(2E+1)^{t+1}$ assignments and factoring as above recovers all words under that width cap, including cyclic shifts and signs. With unrestricted width one can enumerate the necessary budget $\sum_{j>0}|a_j|\le E(E-1)/2$, charging each lift separately.

For a single prime $I=(p,\zeta-\omega)$, if a recovered $f$ has profile $h$ with $h(\omega)=0$, then $f$ or $\bar f$ lies in $I$ because the residue field is a domain. Check membership and energy directly. The degree-64 replay starts with a supplied profile at energy four. The third-power automorphism gives a word of width 14, $1-Z^5-Z^{10}+Z^{14}$. Both ordinary spectral factors pass independent residue, polarization and integer determinant checks after choosing the conjugation and undoing the chart change. At degree eight the replay also exhibits an integral solution lost by setting the middle lag to zero. [Exact replay](../code/experiments/aperiodic_profile.py)

The running time uses coefficient energy. For the general promised primitive problem the verified integer frame $U$ has a rational left inverse and $\|Ux\|^2\le H=\operatorname{poly}(rn)$ throughout the search ball. Packing its rows into one coefficient word gives the same polynomial recovery bound for supplied ordinary autocorrelations of $Ux$. Check the left inverse, integral coordinates, original metric and requested residue on every output. This charges the existing quasipolynomial frame construction and still requires a way to obtain suitable autocorrelations. [Frame and bit bounds](ROBUST_MOMENT_RECOVERY.md)
