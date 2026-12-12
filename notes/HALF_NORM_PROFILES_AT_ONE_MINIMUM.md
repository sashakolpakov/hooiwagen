# Exponentially many half-field norm profiles on one shortest word

Let $n=2m$ be dyadic, $X^n=-1$, $Y=X^2$, and write $F=\mathbb Q(Y)$. The coefficient inner product has the power basis orthonormal. Write $H(a)=a\bar a\in F^+$ for the full Hermitian norm, and $q(a)$ for its normalized trace, the squared coefficient norm. Let $P$ be the coefficient ideal cut out by $f(\omega)=0\pmod p$, where $\omega$ has order $2n$.

There are two different counts at an even/odd split. A table of all individually attainable labels can already be exponential at one child grade. In a two-arm sum join, even the pairs of norm profiles actually attained in decompositions of **one fixed shortest word** can be exponential, with the two scalar grades fixed. The latter uses the freedom to allocate sites between the two arms.

## A table at the fixed even/odd cut

Write $\mu$ for the squared minimum of $P$. Assume $\mu>n/64$ and $n$ sufficiently large. Put $k=\lfloor n/512\rfloor$, $L=m/8$, and form lower-field words
$$
 a_S=1+\sum_{j\in S}Y^j,\qquad S\subseteq\{L,\ldots,2L-1\},\quad |S|=k-1 .
$$
Every word has grade $k$, and the coefficients of $H(a_S)$ at lags $L,\ldots,2L-1$ give the indicator of $S$. Differences of two occupied high sites have absolute value less than $L$; the negative lags wrap outside the reading interval. Thus $\binom{L}{k-1}=2^{\Omega(n)}$ Hermitian norms occur at this one grade, even after quotienting by signed rotations, which already preserve $H$.

Each $a_S$ is the unique nearest representative of its child syndrome $a_S(\omega^2)$. A different no-costlier representative would give a nonzero native difference, embedded in the even sites, of squared norm at most $4k<\mu$. In fact this proves uniqueness even against representatives in the full ambient coefficient lattice of the parent. The statement prices the set of individually attainable leaders. For a fixed even/odd cut, an algorithm can still try to find a profitable pair without constructing this table.

## Complete decompositions at the first occupied grade

**Proposition.** Fix any physical word $f$. Suppose in one parity lane there are $2k$ sites of the same nonzero absolute coefficient. In a join $f=u+v$, the ordered pairs of Hermitian norms of the two restrictions to this lane assume at least
$$
                 2^{\max(0,\lceil k/2-\sqrt{2k}\rceil)}
$$
different values on allocations with the same two exact scalar arm grades, each at most $\lceil q(f)/2\rceil$. The exterior allocation is identical across all records. At most one exterior digit needs to be split into same-sign integer parts. The bound holds for either lane.

Order the chosen sites in lower-lane coefficient coordinates $0\le i_1<j_1<i_2<j_2<\dots<i_k<j_k<m$. In each pair give one original signed coefficient to each arm. Every switch preserves both scalar grades. After the paired contributions, the remaining digits have energy $E$. Give successive whole exterior digits to the first arm up to the first digit $c$ that would cross its remaining cap $\lceil E/2\rceil$. The digits after $c$ fit the other cap. The two leftover capacities $A,D\ge0$ satisfy $A+D\ge |c|^2$. Then $\lfloor\sqrt A\rfloor+\lfloor\sqrt D\rfloor\ge |c|$: if the two floors summed to at most $|c|-1$, their squared sum plus twice their sum would be at most $|c|^2-1$. Split $c$ accordingly. If no crossing occurs there is nothing to split.

Let $b\ne0$ be the entire original word in the selected lane, and let $a$ be the restriction of $u$. The difference of the two observed norms is
$$
 H(a)-H(b-a)=a\bar b+\bar a b-H(b).
$$
In the real coefficient space $F\otimes_{\mathbb Q}\mathbb R$, let $C(z)=c\bar z$ for $c=b/\bar b$. This is an orthogonal involution since $c\bar c=1$, and $\Pi=(1+C)/2$ is its orthogonal projection onto its fixed space. The linear part of the displayed norm difference is $2\bar b\Pi(a)$. Multiplication by $\bar b$ is invertible at all embeddings.

Normalize the $k$ switch directions to $d_l=(\epsilon_iY^i-\epsilon_jY^j)/\sqrt 2$, where the signs are the original coefficient signs. They are orthonormal. Write $c=\sum c_sY^s$ in the power basis, so $\sum_s c_s^2=1$. With subscripts reduced modulo $m$, negacyclic signs give
$$
 |\langle d_l,Cd_l\rangle|\le (|c_{2i}|+|c_{2j}|)/2+|c_{i+j}|.
$$
Among the $2k$ distinct sites, a doubled subscript occurs at most twice. The ordinary sums $i_l+j_l$ strictly increase and are less than $2m$, hence a paired sum reduced modulo $m$ occurs at most twice. Cauchy–Schwarz bounds the sum of the right side over $l$ by $\sqrt{k}+\sqrt{2k}\le 2\sqrt{2k}$. On the span of the switch directions, the positive compression of $\Pi$ has eigenvalues at most one; its rank, equal to the rank of the projected directions, is at least its trace. Thus
$$
 \mathrm{rank}\{\Pi d_l\}\ \ge\ \sum_l\langle d_l,\Pi d_l\rangle
                 \ \ge\ k/2-\sqrt{2k}.
$$
Fix all switches outside an independent subset of projected directions and vary every switch inside it. The different binary choices give different affine sums, hence different norm differences and different ordered pairs of norms. This proves the proposition. At least one arm alone takes the square root of the displayed number of different norm profiles. Signed rotations on either arm preserve all profiles already.

## Even approximate profile covers can be exponential

Let $h$ be the common digit magnitude in the chosen pairs. For a real-field norm difference $D$, use the metric
$$
 \|D\|_{b}^{2}=\frac{1}{4m}\operatorname{Tr}_{F/\mathbb Q}\!\left(\frac{D^2}{H(b)}\right).
$$
This metric only uses the total lane's Hermitian norm $H(b)$. For two allocations, the distance between their norm differences in this metric is exactly $\|\Pi(a-a')\|_2$. For large $k$, covering all their norm differences by balls of radius $h\sqrt{k}/(8\sqrt{2})$ in this metric requires $\exp(\Omega(k))$ balls, including when the centers are arbitrary.

Indeed let $D_0$ denote the isometry whose columns are the normalized switch directions. The scaled image of the random allocation is an affine translate of $\Pi D_0\epsilon$, times $h/\sqrt{2}$, for independent uniform signs $\epsilon$. The matrix $V=\Pi D_0$ has operator norm at most one and $\|V\|_{\rm Frob}^2\ge k/2-\sqrt{2k}$. For any center $z$, the distance $Z=\|V\epsilon-z\|_2$ is convex and 1-Lipschitz on the sign cube; $\mathbb E Z^2=\|V\|_{\rm Frob}^2+\|z\|_2^2\ge k/3$ eventually. Talagrand's convex Lipschitz inequality gives $\Pr(|Z-M|\ge t)\le4e^{-t^2/16}$ for a median $M$. Integration gives $\mathbb E(Z-M)^2\le64$, hence $M\ge\sqrt{k/3}-8\ge\sqrt{k}/4$ eventually. Any ball of radius $\sqrt{k}/8$ in the scaled images therefore contains mass at most $4e^{-k/1024}$. The union bound gives the covering claim. [Talagrand's inequality in this normalization, Theorem 5.3](https://sites.math.duke.edu/~nickcook/teaching/24spring690/hdp.pdf#page=22)

## Native instances with linearly many switches

For all sufficiently large dyadic $n$, outside an exponentially small fraction of primes $p\equiv1\pmod{2n}$ in $[2^{n/4},2^{1+n/4}$), every minimum, for every primitive $\omega$, has support at least $\eta n$ for an absolute $\eta>0$. Indeed $2^n>p$, so two binary words collide and $\mu\le n$. At support size $s\le\eta n$, the count of candidate words through $n$ is at most
$$
                  \binom ns 2^s\binom ns.
$$
Here the nonzero absolute coefficients have positive integer sum at most $n$. Sum over $s\le\eta n$, taking $2H_2(\eta)+\eta<1/4$. Each nonzero word in this list can vanish at a primitive root for only $O(\log n)$ interval primes: its nonzero absolute field norm is at most $n^{n/2}$. Siegel–Walfisz gives $2^{n/4-o(n)}$ primes in the progression since $2n=O(\log p)$. The same argument applied to all words of squared energy at most $n/64$, counted by $2^{n/64}\binom{n+\lfloor n/64\rfloor}{\lfloor n/64\rfloor}\le 2^{.14n}$ as an upper bound, gives the condition of the fixed-cut result on this family. [Prime theorem in arithmetic progressions](https://kskedlaya.org/ant/chapter-11.html) · [Coefficient support estimates](FOURIER_SHELL_SELECTION.md)

Choose fixed $D$ with $1/(D+1)^2<\eta/2$. A word of energy at most $n$ has at most $n/(D+1)^2$ coefficients of magnitude $>D$. One parity and one magnitude in $1,\ldots,D$ therefore contain $\Omega(n)$ sites of any shortest word. The proposition supplies exponentially many different **globally attained paired field norms at one and the same first-shell word**, even with its two exact arm grades and all exterior coefficients fixed. This strengthens the count of raw residue keys on balanced decompositions. It is a lower bound on explicit profile lists in these joins. Determining one winning fixed even/odd pair remains open in this regime. [Raw-score switch cubes](SEEDED_MIDDLE_KEYS_ON_ONE_MINIMUM.md) · [Near-minimum membership trellises](LIVE_SPLIT_PRIME_TRELLIS.md)

## Exact finite example

In degree 16 take $p=4294967969$, $\omega=375894760$. Exact integral ball enumeration finds 64 signed minima, all of squared length 27. One is
$$
 (1,0,1,3,-1,-1,1,-1,-1,-2,0,2,1,0,-1,1).
$$
Use the three pairs of zero-based physical sites $(0,2),(4,6),(8,12)$ and freeze all other allocations. The eight decompositions of this same word all have arm grades $(14,13)$. Their even-lane Hermitian norm differences have affine dimension three and assume eight distinct values. The replay checks primality, root order, the complete first shell, and both field norms in each decomposition. [PARI/GP replay](../code/experiments/half_norm_profiles.gp)
