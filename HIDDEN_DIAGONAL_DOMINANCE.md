# Discovering a hidden sparse-row metric in ring rank one

Let $n\ge2$ be a power of two, $K=\mathbb Q(\zeta_{2n})$, $R=\mathbb Z[\zeta_{2n}]$, and $\zeta=\zeta_{2n}$. The input is an integer basis of $L$, its integral positive definite Gram matrix $G$, and the matrix of an isometry $J$ giving $L$ ring rank one over $R$, with $\zeta$ acting as $J$. Write $\|a\|_c^2=\operatorname{Tr}_{K/\mathbb Q}(a\bar a)/n$ for squared coefficient norm.

For a positive integer $s$, define the finite set of rows and its cone by
$$
 \mathcal A_s=\{a\in R:0<\|a\|_c^2\le s\},\qquad
 \mathcal C_s=\Big\{\sum_{a\in\mathcal A_s}w_a a\bar a:w_a\in\mathbb R_{\ge0}\Big\}.
$$

**Theorem.** From the supplied integer presentation one can list, up to signed powers of $J$, every $R$-generator $b$ whose metric in the basis $b,Jb,\ldots,J^{n-1}b$ has profile $h\in\mathcal C_s$. For every such chart the algorithm computes an exact shortest vector of the original lattice. Its expected zero-error quantum time is $(2n+1)^{O(s^4)}\operatorname{QP}(S)$, where $S$ is the expanded input bit length. This is quasipolynomial for $s=\operatorname{polylog}(S)$. Row weights and a generator are both recovered from the input. A completed empty list certifies the absence of such a chart. The case $n=1$ is immediate from the supplied integer basis.

## Intrinsic profile and its size

Use the Hermitian form
$$
 H(x,y)=\sum_{j=0}^{n-1}\langle x,J^j y\rangle\,\zeta^j.
$$
It is $R$-linear in its first argument and conjugate-linear in its second. Its constant coefficient is $\langle x,y\rangle$. Obtain the integral ideal $P=\langle H(L,L)\rangle_R$ by HNF on the pairings of all integer basis vectors and their root translates. Choose any nonzero integer basis vector $e$. Its orbit is a rational basis since $X^n+1$ is irreducible. In the chart $e\mapsto1$, the lattice becomes a fractional ideal $I$ and $H(x,y)=\alpha x\bar y$, where $\alpha=H(e,e)$. Positive definiteness of the original form makes $\alpha$ totally positive. Hence $P=\alpha I\bar I$. Put $g=N(P)^{1/n}\ge1$. The power basis is orthonormal, so $P$ has coefficient covolume $N(P)$. Also $N(P)=N(\alpha)N(I)^2=\det G$. [Polarization conventions](POLARIZATION_DECODING.md)

For a generator $b$, let $h=H(b,b)$. This is a totally positive element of $R$ with $(h)=P$. The geometric mean of its $n$ embedding values is $g$, and $q(zb)=\operatorname{Tr}(hz\bar z)/n$. Suppose $h=\sum_a w_a a\bar a$. The geometric mean is homogeneous and superadditive on positive vectors by weighted AM–GM. The geometric mean of the conjugates of $a\bar a$ is $|N(a)|^{2/n}\ge1$ for every row. Write $\|\cdot\|_1$ for coefficient $\ell^1$ norm. Integral coefficients give $\|a\|_1\le\|a\|_c^2\le s$, and negacyclic multiplication is submultiplicative for $\|\cdot\|_1$. Thus
$$
 \sum_a w_a\le g,\qquad
 \|h\|_1\le\sum_a w_a\|a\|_1^2\le s^2g.
 \tag{1}
$$
These bounds hold for every nonnegative representation of $h$.

## Rational targets and exact chart recognition

Compute the smallest integer $k$ with $k^n\ge16^nN(P)$ by integer comparisons. Set $a_*=k/16$, $D=s^2a_*$, and $N=16s^4$. Then $g\le a_*\le17g/16$. Enumerate all ordered strings of $N$ atoms from $\{0,\pm1,\pm\zeta,\ldots,\pm\zeta^{n-1}\}$, with rational target $t=(D/N)\sum_i Z_i$.

For coverage fix $h=\sum h_j\zeta^j$ satisfying (1). Choose its signed $j$-th coordinate atom with probability $|h_j|/D$, assigning the remaining probability to zero. Each draw has mean $h/D$ and expected squared norm at most one. Independence gives $\mathbb E\|h-(D/N)\sum_i Z_i\|_c^2\le D^2/N$. One enumerated target is therefore within $D/\sqrt N\le17g/64<g/3$ of $h$.

Convert each target to rational coordinates in the HNF basis of $P$. Apply Theorem B(a) in coefficient metric with $\gamma=3$. The least normalized determinant of $P$ is $g$, since the first canonical filtration space is $J$-invariant and the rational root action is irreducible. A successful list contains every point within $g/3$ of the target and has size at most one. A returned point is nearest to the target because the list contains at most one point. Its norm is at most twice the target norm, using the competing point zero, so its coefficient bit length is polynomial in the input and $\log(s+1)$. Deduplicate the lists. [Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414) and [Remark 26.4(d)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDetails/P01/PartFour.lean#L119)

For each candidate test reality, total positivity and $(h)=P$. For real $h$, total positivity is equivalent to positive definiteness of its rational multiplication matrix in the power basis. Enumerate $\mathcal A_s$ using all sums of $s$ signed coordinate atoms, including zero atoms, then deduplicate and check the norm. This covers every eligible word because $\|a\|_1\le s$. Form the rational linear feasibility problem $h=\sum_a w_a a\bar a,\ w_a\ge0$ in coefficient coordinates. Exact polynomial-time linear programming in the explicit matrix size decides cone membership and returns rational weights when feasible. A basic feasible solution uses at most $n$ positive rows and has polynomial bit length in $n,\log s$, and the bit length of $h$.

Set $w=h/\alpha$, so $I\bar I=wR$. The polynomial-time prescribed-generator algorithm decides whether $I$ has a generator $c$ with $c\bar c=w$ and returns one when it exists. Convert $b=ce$ to the original integer coordinates, and verify $H(b,b)=h$, orbit determinant $\pm1$, and the rational cone certificate. The input ideal may be nonprincipal. Two generators with the same profile differ by a unit $\varepsilon$ with $\varepsilon\bar\varepsilon=1$. Its integral coefficient vector has squared norm one, so $\varepsilon=\pm\zeta^j$. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3#S1.Thmtheorem3)

## Exact minimum in a recovered chart

Use $z=1$ as the initial incumbent. For any recovered representation,
$$
 q(zb)=\sum_a w_a\|az\|_c^2.
$$
If $z\ne0$ beats the incumbent, at least one positive row has $0<\|az\|_c^2<\|a\|_c^2\le s$. For each positive row $a$, enumerate the nonzero coefficient words $y$ with $\|y\|_c^2<\|a\|_c^2$, form the exact quotient $z=y/a\in K$, and retain it when $z\in R$. Return the lowest original energy among the retained $zb$ and $b$. A tie with $b$ is already attained. This scans at most $n(2n+1)^s$ words after the cone certificate is known, even when the actual minimizer has many nonzero coefficients.

There are $C=(2n+1)^{16s^4}$ decoder targets. Their bit lengths and the ideal and field arithmetic per target are polynomial in $S+\log(s+1)$. Cone construction and solving the explicit LP cost $(2n+1)^{O(s)}\operatorname{poly}(S)$ per candidate. The decoder always either signals failure or returns a correct list, with success probability at least $1/2$. Retrying failed calls until success gives the stated expected bound. Alternatively, allow $\lceil\log_2(C/\epsilon)\rceil$ independent attempts per target and report inconclusive if any target exhausts its attempts. This costs an additional $O(\log(C/\epsilon))$ factor and makes the inconclusive probability at most $\epsilon$. [Released failure convention](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean#L138)

## Diagonal dominance and a strict enlargement

For $s=2$, the cone is precisely weak diagonal dominance of the orbit Gram. Reality of $h$ gives $h_{n-j}=-h_j$ and $h_{n/2}=0$. Each row has diagonal $h_0$ and absolute off-diagonal sum $2\sum_{1\le j<n/2}|h_j|$. If their difference $\delta\ge0$, then
$$
 h=\delta+\sum_{1\le j<n/2,\ h_j\ne0}|h_j|(1-u_j)(1-\bar u_j),
 \qquad u_j=-\operatorname{sgn}(h_j)\zeta^j.
$$
Conversely each norm-one row is a signed monomial, and each norm-two row is a binomial whose squared-modulus profile is diagonally dominant. Their sums with nonnegative weights preserve this property. Test $\delta>0$ for strict dominance. Here the generator itself attains the minimum. For $z\ne0$, every nonzero $(1-u_j)z$ belongs to $(1-\zeta)R$, the even coefficient-sum ideal, so it has squared norm at least two. Thus $q(zb)\ge\delta+2\sum_j|h_j|=q(b)$, where the sum runs over $1\le j<n/2$.

For a family with **no hidden diagonally dominant chart**, take $n\ge256$, $L=R$, $a=1+\zeta+\zeta^2$, $m=n+1$, and $h=1+m a\bar a\in\mathcal C_3$. Here
$$
 a^{-1}=\frac{1-\zeta}{2}\sum_{j=0}^{n-1}\zeta^{3j}.
$$
The sum has coefficients $\pm1$ because multiplication by three permutes indices modulo $n$, so $a^{-1}$ has coefficients $0,\pm1$. Its energy is $m+\|a^{-1}\|_c^2<2m$. Any nonzero $z$ with $az$ other than a signed monomial costs at least $2m$. Hence all minima are signed root multiples of $a^{-1}$. Their common profile has constant coefficient at most $2n+1$ and equals $m+1/(a\bar a)$. An embedding angle lies within $\pi/n$ of $2\pi/3$, where $1+2\cos\theta$ vanishes. At that embedding $|a|\le2\pi/n$, giving a profile value at least $n^2/(4\pi^2)>4n+2$. Diagonal dominance would bound every embedding by twice the constant coefficient. Since each diagonally dominant generator must be a minimum, none exists. Parseval also gives $\|a^{-1}\|_c^2\ge n/(4\pi^2)$. Each minimizer has at least this many nonzero coefficients in the exhibited sparse-row chart.

## Searching finite-index overcharts

Fix an index cap $M\ge1$. Every $R$-stable overlattice $E\supset I$ with $[E:I]\le M$ is $E=A^{-1}I$ for an integral ideal $A=IE^{-1}$ of norm $[E:I]$. Enumerate all such $A$. There are $O(M^2)$ ideals since their number is at most $M^2\zeta_K(2)$. The Euler product is bounded uniformly here. There is one prime above two of norm two, and each odd prime-ideal norm is $1\bmod 2n$ with at most $n$ primes of any one norm. Therefore $\log\zeta_K(2)\le(4/3)(1/4+n\sum_{j\ge1}(2nj+1)^{-2})=O(1)$. List the prime ideals of norm at most $M$ by factoring $X^n+1\bmod p$ for rational primes $p\le M$, using the unique dyadic prime separately. Enumerate ordered products in nondecreasing prime order and stop when the norm exceeds $M$. This takes $\operatorname{poly}(M,n,S)$ operations, including finite-field factoring by deterministic Berlekamp with enumeration over $\mathbb F_p$.

On $E$, multiply the metric by $[E:I]^2$ to restore Gram integrality, since $[E:I]E\subset I$. The cone is homogeneous, so this scaling preserves its charts. If a chart $E=bR$ is found, the desired points are $bz$ with $z\in A$. The following search enforces this membership and returns the true minimum of $I$.

Write $m=N(A)$, $q_h(z)=q(bz)$ in the original metric, $k=\min(n,\lceil\log_2(4m)\rceil)$, and $D=\lceil(4m)^{1/k}\rceil$. Enumerate the $D^k$ words on the first $k$ coordinates with digits $1-D,3-D,\ldots,D-1$. Independent centered digits have variance $(D^2-1)/3$. Every diagonal entry of the orbit Gram is $q_h(1)$, so the exact mean energy is
$$
 \bar q=k(D^2-1)q_h(1)/3 .
$$
There are at least $4m$ words and at most $2^k4m=O(m^2)$. At least half have energy at most $2\bar q$, so two of those share a residue modulo $A$. Their difference is a nonzero incumbent $\xi\in A$ of energy at most $8\bar q$. Compute it by reducing and sorting the actual words.

Since $q_h(1)=\sum_a w_a\|a\|_c^2$, an optimizer $z\in A$ satisfies
$$
 0<\|az\|_c^2\le \frac{8k(D^2-1)}{3}\|a\|_c^2
$$
for some positive row $a$. Otherwise the weighted sum would exceed the incumbent. Enumerate the indicated row outputs $y$ including equality, retain $z=y/a\in A$, and compare original energies. When $D=2$, the squared coefficient cap is $8ks$, with at most $(2n+1)^{8ks}$ signed-atom strings. When $D>2$, we have $k=n\le\lceil\log_2(4m)\rceil$ and $D\le2(4m)^{1/n}$. The full coefficient box of radius $D\sqrt{8ns/3}$ has at most $4m[C_0(1+\sqrt{ns})]^n$ words for an absolute $C_0$. These bounds give total time $\operatorname{poly}(M,S)(2n+1)^{O(s^4+s\log(2M))}\operatorname{QP}(S+\log(2M))$.

**Coefficient-ball refinement.** Write $B_n(t)=\{x\in\mathbb Z^n:\|x\|_c^2\le t\}$, and take the least integer $t$ with $|B_n(t)|\ge4m$. Subtracting a suitable signed coordinate unit takes every boundary point into $B_n(t-1)$, so $|B_n(t)|\le4m(2n+1)$. Increasing the squared radius and traversing coefficient prefixes generates this ball in polynomial time in $n,m$ because every prefix extends by zeros and $t=O(m^2)$ already follows from one coordinate. The ball's sign symmetries remove the energy cross terms, giving mean energy at most $tq_h(1)$. The same collision argument bounds $\mu(I)\le8tq_h(1)$ and puts at least one optimizer row output in $B_n(8st)$. The coefficient-ball decomposition with $c=8s$ writes every word there as a sum of at most $80s+2$ words in $B_n(t)$. Thus row search costs $(nm)^{O(s)}\operatorname{poly}(S)$. [Coefficient-ball decomposition](KERNEL_ROW_SEARCH.md)

Including enumeration of all overideals and chart discovery, the refined expected bound is
$$
 \operatorname{poly}(M,S)
 \left[(2n+1)^{O(s^4)}\operatorname{QP}(S+\log(2M))+(nM)^{O(s)}\right].
$$
A hidden sparse-row overchart of quasipolynomial index therefore suffices for exact SVP when $s=\operatorname{polylog}(S)$, including nonfree initial ideals. Any one recovered overchart gives the true minimum of $I$. An empty completed search certifies that no such overchart exists within the two supplied caps.

**Scope.** In the original metric put $g_I=(\det G_I)^{1/n}$, $g_E=g_I/m^{2/n}$. Equation (1) gives $q_h(1)\le s g_E$. The scaling used for chart recognition cancels. For $4m\le2^n$, the symmetric-digit bound reads
$$
 \mu(I)/g_I\le8s\lceil\log_2(4m)\rceil\,m^{-2/n}.
$$
For every $m$ the ball proof also gives $\mu(I)/g_I\le8st\,m^{-2/n}$. The native split-prime family has $g_I=p^{2/n}=O(1)$ and $\mu(I)>n/64$ for almost all primes in its interval. Hence on this family $s\log(2M)=\Omega(n)$ whenever $4M\le2^n$. [Split-prime minimum bound](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)
