# Recognizing and collapsing a rank-one isometry tower

Let $K=\mathbb Q(\zeta)$ with $\zeta$ of order $2n$, where $n\ge2$ is a power of two. Write $R=\mathbb Z[\zeta]$, $\pi_K=1-\zeta$, and $|x|^2=\operatorname{Tr}_K(x\bar x)/n$. Consider a fractional $R$-ideal $I$ with positive definite metric
$$
 q(x)=\operatorname{Tr}_K(\alpha x\bar x)/n,\qquad \alpha\in K^+\text{ totally positive}.
$$
Write $\mu(I)$ for its least nonzero squared length. Given an integral Gram matrix $G$ and the rank-one root action, rational orbit coordinates of any nonzero basis vector give $I$ and $\alpha$ in polynomial time. The polarization ideal is $P_I=\alpha I\bar I$, with $N(P_I)=\det G$. A common rational scaling accommodates a rational input metric. [Polarization conventions](POLARIZATION_DECODING.md)

A single polynomial-time test recognizes whether integral semilinear isometries allow a jump to a specified dyadic subfield. On success the fixed child contains a shortest vector. For a full tower down to $\mathbb Q(i)$, one prescribed-generator call recovers a chart and gives the minimum explicitly.

## A direct jump to a subfield

Let $m\mid n$, $2\le m<n$, $d=n/m$, $\eta=\zeta^d$, $F=\mathbb Q(\eta)$, $R_F=\mathbb Z[\eta]$, and $\pi_F=1-\eta$. The generator $\tau(\zeta)=\zeta^{1+2m}$ has order $d$ because $v_2((1+2m)^k-1)=v_2(2m)+v_2(k)$. Test $\tau P_I=P_I$. On equality form
$$
 J_c=I/(\tau I),\qquad w=\tau\alpha/\alpha,\qquad J_c\bar J_c=wR .
$$
The deterministic prescribed-generator algorithm decides whether there exists $c$ with $(c)=J_c$ and $c\bar c=w$, and returns one on success. These conditions are equivalent to $c\tau$ being an integral isometry of $I$ semilinear for $\tau$. Every such map in ring rank one has this form. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3)

The relative norm $N_{K/F}(c)$ is a unit whose product with its complex conjugate is one. All its absolute embedding values are one, so it is a root of unity in $\mu_{2m}$. The root norm sends $\zeta$ to $\zeta^{S_d}$, where $S_d=\sum_{j<d}(1+2m)^j$ has $v_2(S_d)=v_2(d)$. It therefore maps $\mu_{2n}$ onto $\mu_{2m}$. Multiply $c$ by a root to arrange $N_{K/F}(c)=1$. Hilbert 90 gives $c=b/\tau b$. Compute a nonzero $b$ by solving the rational linear equations $b=c\tau b$. The ratio of any two normalized solutions for $c$ is a root in the kernel of the root norm. This order-$d$ kernel equals the image of $r\mapsto r/\tau r$ on $\mu_{2n}$, so root multiplication identifies their fixed children.

Set $\beta=\alpha b\bar b\in F$ and $I'=I/b$. The ideal $I'$ is $\tau$-stable. Away from two, the extension is unramified and the valuations of $I'$ are constant on all primes above a fixed prime of $F$. At two the unique prime is totally ramified and $(\pi_F)R=(\pi_K)^d$. Thus for a fractional $R_F$-ideal $A$,
$$
 I'=\pi_K^e A R,\qquad 0\le e<d .
 \tag{1}
$$
Compute $A$ as the projection of $I'$ onto the constant block in the basis $1,\zeta,\ldots,\zeta^{d-1}$ over $F$. All blocks belong to $A$, and every $a\in A$ occurs as that constant block in $(1-\zeta)^e a$ since $e<d$. Test (1) for the $d$ possible exponents by HNF. These computations apply to fractional ideals without factoring them.

Write $z=\sum_{h<d}\zeta^h z_h\in I'$. Relative trace orthogonality gives
$$
 q(bz)=\sum_{h<d} Q(z_h),\qquad Q(y)=\operatorname{Tr}_F(\beta y\bar y)/m.
$$
Put $\delta=\mathbf 1_{e>0}$. The fixed child in these coordinates is $C=I'\cap F=\pi_F^\delta A$, by the valuation description. A vector with just one nonzero block rotates by a power of $\zeta$ into $C$ with the same energy. A vector with two or more nonzero blocks has energy at least $2\mu_Q(A)$. Since $1+i\in\pi_F R_F$ and $Q((1+i)y)=2Q(y)$, the child has minimum at most $2\mu_Q(A)$ even when $e>0$. Consequently $\mu(I)=\mu_Q(C)$, with the exact witness lift $y\mapsto by$. The assumption $m\ge2$ places $i$ in the child field. For example, the Gaussian ideal $(1-i)$ has minimum two and its real fixed line has minimum four. [Semilinear descent](SEMILINEAR_DESCENT.md)

A direct jump supplies every intervening integral fold by taking powers of its isometry. Conversely, compose binary integral isometry folds. For one edge of ramification parity $\epsilon$, write $I/v=\pi_K^\epsilon A_1R$ with child $\pi_{F_1}^\epsilon A_1$ over the intermediate field $F_1$. If the child already has presentation $a_1\pi_{F_1}^{e_1}A R_{F_1}$ over the desired field $F$, then the parent has presentation $(v a_1)\pi_K^{2e_1-\epsilon}AR$, and $\alpha(v a_1)\overline{(v a_1)}\in F$. Powers of $\pi_F$ may be absorbed into $A$ to normalize the exponent. Such a presentation supplies the parent isometry via $b/\tau b$. Thus the recognizable jump lengths are nested. Binary search among the powers of two takes $O(1+\log\log n)$ prescribed-generator tests to find the maximal jump. This equivalence uses the integral isometry at each fold.

All operations at a proposed jump have polynomial bit complexity. In particular $b$ is a kernel vector of a rational matrix of degree $n$. The index of $I'$ in the block lattice $A^d$ is $2^e$, and $[A:C]=2^\delta$. For their respective Gram matrices this yields
$$
 \det G_C=2^{2\delta-2e/d}(\det G_I)^{1/d}\le4(\det G_I)^{1/d}.
$$
The actual child inherits an integral metric from $I$. When storing successive children, LLL on each child bounds basis lengths by $2^{O(n^2)}\det G_C$ in squared norm using the integral minimum bound and the Gram–Schmidt product. The smallest Gram eigenvalue then bounds root-action coordinates and integral lift coordinates in the preceding reduced basis by numbers of polynomial bit length. Products of the at most $\log_2 n$ witness maps still have polynomial bit length in the original input.

## The full tower through one generator test

The full chain to $\mathbb Q(i)$ is equivalent to the existence of $a\in K^\times$, $c\in\mathbb Q_{>0}$ and an integer $0\le e<n/2$ with
$$
 I=a\pi_K^eR,\qquad \alpha a\bar a=c.                     \tag{2}
$$
Indeed the Gaussian child ideal is principal and its totally real metric weight is rational. Apply (1) and absorb its Gaussian ideal generator into the gauge. Since $(1+i)R=(\pi_K)^{n/2}$ and $(1+i)(1-i)=2$, changing the gauge by a power of $1+i$ normalizes the exponent while preserving rationality of $c$. Conversely (2) itself supplies a jump to the Gaussian field. For $n=2$ take $e=0$.

Taking norms in (2) gives $\det G=c^n4^e$. Thus $2e\equiv v_2(\det G)\pmod n$ selects at most one exponent in the prescribed range. Test that exponent, and extract $c$ by exact rational $n$th-root tests on the reduced numerator and denominator of $\det G/4^e$. For $J=I\pi_K^{-e}$ verify $J\bar J=(c/\alpha)R$, and apply the prescribed-generator algorithm once to $(J,c/\alpha)$ to obtain $a$. All comparisons are exact and polynomial in the expanded input size. Failure certifies that (2) does not hold. Success gives
$$
 \mu(I)=
 \begin{cases}
 c,&e=0,\quad\text{attained by }a,\\
 2c,&1\le e<n/2,\quad\text{attained by }a(1+i).
 \end{cases}
$$
In the second case all coefficient words in $\pi_K^e R$ have even coefficient sum, so none has squared norm one, and $1+i$ has squared norm two.

## Imposing a symmetry while retaining the original congruences

There is also a construction with two known full towers at once. After a fixed-rank coefficient reduction, their intersection retains the exact original congruences and recovers every minimizing vector. On a single split prime the two lattices can even be chosen as scalar coefficient cubes without adding dimensions. Each prices a dyadic branch in polynomial time. Their costs can be attained by different vectors, which is why the intersection search must charge the surviving branches. [Two symmetric lattices for general inputs](SYMMETRIC_GRAPH_INTERSECTION.md) · [One-prime construction and prefix tests](SYMMETRIC_INTERSECTION_SEARCH.md)

Suppose a metric overideal $E\supset I$ of index $M$ passes the cut to $F$. Apply (1) to $E$, so $E/b=\pi_K^e AR$. Work on the original $I$ throughout. The $d$ blocks $z_h\in A$ of $x/b$ have energies $Q(z_h)$ summing to $q(x)$. A cutoff on the number of occupied blocks permits a search even if the original minimum misses the fixed child entirely.

Put $\ell=\lfloor\log_2 M\rfloor+1$. Given any $x\in I$ occupying $t\ge2\ell$ blocks, choose its $\ell$ least energetic occupied blocks. For every subset of these, keep its blocks, multiply by $1+i$, restore the factor $b$, and take the class modulo $I$. **Every candidate belongs to $E$** because $(1+i)AR\subseteq\pi_F AR\subseteq\pi_K^e AR$. There are $2^\ell>M$ subsets. Two have the same class, and their difference is a nonzero point of $I$ supported on at most $\ell$ blocks. Distinct block positions cannot cancel. Its squared energy is at most
$$
                  (2\ell/t)\,q(x).
$$
Indeed, its nonzero blocks are signed copies of the selected blocks multiplied by $1+i$. Their energies add, and the $\ell$ lightest terms sum to at most $\ell/t$ of the total. At most $2M$ labels are sorted using integer lattice membership. This **constructs** a no-more-expensive replacement from the point being cut. At equality it strictly decreases the number of occupied blocks.

A sharp counting version uses a shortest $x$ chosen to have the smallest support among ties. Color all $2^t$ subsets by the same residue construction. For two different subsets in one color, the energy of the blocks in their symmetric difference must exceed $q(x)/2$. Otherwise their scaled difference is another input vector of no larger energy, on fewer than $t$ blocks. Within each color the real sign vectors with coordinates $\pm\sqrt{Q(z_h)}$ therefore have pairwise strictly negative inner products. There are at most $t+1$ such vectors in $\mathbb R^t$. Indeed any $t+2$ points admit an affine dependence. Separating the positive and negative coefficients would express one vector as two convex combinations on disjoint index sets, whose inner product is negative although it equals the squared norm of that vector. Hence
$$
                         2^t\le M(t+1).
$$
Let $T$ be the smaller of $d$ and the largest integer allowed by this inequality. In particular $T\le\log_2 M+O(\log\log(2M)+1)$. At $M=1$ the bound gives a single occupied block. If $e=0$, unscaled subset words already lie in $E$. Two distinct subsets in one color must then be complements, giving the sharper $2^t\le2M$.

Enumerate supports of size at most $T$. For each support $U$ use an integer kernel to form
$$
               I\cap b\bigoplus_{h\in U}\zeta^h F
$$
and keep its actual Gram matrix. Each child lies in the original ideal. The union contains a shortest vector. A child has integer dimension at most $mT$, and an exact LLL basis followed by sphere enumeration through its first basis-vector energy takes $2^{O((mT)^2)}\operatorname{poly}(S)$ time. For a $3/4$-LLL basis each squared Gram–Schmidt length is at least $2^{1-mT}$ times the first squared length. This bounds the number of coefficients tried in each dimension. Overideal enumeration and recognition at a supplied index cap $M$ are polynomial in numerical $M$ and the input length, as detailed below. Thus a successful partial symmetry down to degree $m$ gives total deterministic time
$$
      \operatorname{poly}(M,S)\,(d+1)^{O(T)} 2^{O((mT)^2)} .
$$
In particular $m,\log(2M)=\operatorname{polylog}(S)$ suffice for quasipolynomial exact SVP on the original input. The inherited weight may vary across embeddings of the child field, and the original ideal need not have the overideal's symmetry.

For the coefficient prime ideal with $n=128$, $p=257$ and $\omega=3$, choose $E=R$ and $F=\mathbb Q(i)$. The fixed Gaussian axis has squared minimum 257. The original squared minimum is three. Since $e=0$, the sharper $2^t\le514$ preserves a minimum on at most nine of the 64 blocks. On an actual input vector occupying all 64 blocks, a modular collision constructs a four-block vector and reduces squared length from 11,088 to eight. Independently, $1+X-X^{96}$ has squared length three and the order of $3$ excludes lengths one and two. The [exact replay](../code/experiments/wide_isometry_fold.py) also checks the partial and complete isometry formulas.

### Combining cuts from different symmetries

Two cuts may each preserve a minimum and still preserve different minimizers. For repeated cutting we can retain **every** minimizer. For any shortest $x$ with $t$ occupied blocks, two distinct same-residue subsets have symmetric-difference energy at least $q(x)/2$. A smaller sum would make their scaled difference strictly shorter. The weighted sign vectors of one residue therefore have pairwise nonpositive inner products. For $N$ such unit-normalized vectors, their Gram matrix $H$ has $\sum_{i\ne j}H_{ij}^2\le-\sum_{i\ne j}H_{ij}\le N$, using $H_{ij}\in[-1,0]$ and $\mathbf1^{\mathsf T}H\mathbf1\ge0$. Hence $N^2=(\operatorname{tr}H)^2\le t\operatorname{tr}(H^2)\le2tN$. Consequently every shortest vector obeys
$$
                       2^t\le 2Mt .
$$
For $e=0$ the unscaled difference of two same-residue subsets has energy strictly smaller than $q(x)$ unless they are complements. Thus $2^t\le2M$ holds for every minimum in this case.

For a supplied chart these inequalities cost polynomial time in the bit length of $M$ to impose on a point. They can be intersected in unrelated gauges and in any order. For example, on a remaining rational linear subspace $W$, compute which block coordinate maps are nonzero on $W$. Let $T$ now denote the largest block count allowed by the all-minimum bound for this chart. If more than $T$ maps are nonzero, choose any $T+1$ of them. Every global minimum in $W$ vanishes under at least one of the chosen maps. Replace $W$ by the union of their kernels intersected with $W$. Each child has strictly smaller dimension. Compute each intersection from all its original rational equations to keep bit lengths polynomial. Discard zero subspaces. Solve an unsplit subspace with the actual lattice $I\cap W$ and its restricted metric.

For a tree of maximum split depth $h$, largest branching $b_0$, and maximum unsplit nonzero leaf dimension $k$, this exact search takes $(1+b_0)^{O(h)}2^{O(k)}\operatorname{poly}(S')$ time, where $S'$ includes all supplied chart descriptions. This counts all children and uses exact SVP on each leaf. The dimension drop certifies progress along a branch. A total bound must also account for branching.

### Repeating the cut with the original residue at every level

For an exact ambient isometry we can avoid enumerating supports altogether. After the gauge change put $I'=I/b$, $D=AR$ and $E'=(1-\zeta)^eD$, where $[E':I']=M$. Each of the $d$ sites is an element of the actual fractional ideal $A$ with squared metric $Q$. We describe an exact algorithm with total work $2^{O(m)}\operatorname{poly}(M,S)$, including recognition at the given index cap.

The one-dimensional residue space $A/\pi_FA$ over $\mathbb F_2$ is computed by integer linear algebra. Write $v_h$ for the residue bit of block $z_h$. In $D/\pi_FD$ the shift wraps with $\eta=1$, so this quotient is the length-$d$ binary polynomial module $\mathbb F_2[X]/(1+X)^d$. This identification uses the block residues and works for a nonprincipal $A$. Since $\pi_FD=(\pi_K)^dD\subset E'$, membership in $E'$ is precisely divisibility of $\sum_h v_h X^h$ by $(1+X)^e$.

The additional membership in $I'$ is enforced by an additive label on every block. Write $E'/I'=\bigoplus_j\mathbb Z/a_j$ with $a_j\ge2$, and let $l_j$ be integer lifts on $E'$ of the Smith coordinate maps. Extend them rationally to $D$. As $2D\subset E'$, the labels
$$
 \psi(z)=(2l_j(z)\bmod 2a_j)_j
$$
are integral on all of $D$. Their group has size at most $M^2$. On $E'$ the vanishing of these labels is exactly membership in $I'$. In particular a block in position $h$ has label $\psi(\zeta^h z_h)$.

For each position, residue bit, additive label and nonzero flag, compute the least block energy and a realizing vector. The constraints give either an empty set or a coset of a full lattice in the $m$ coordinates of $A$. For a nonzero block use exact CVP in a coset excluding zero and exact SVP if the coset contains zero. A zero block is tested directly. These problems with rational positive Gram matrix have deterministic cost $2^{O(m)}\operatorname{poly}(S)$. For an explicit rational Euclidean model take a rational $LDL^{\mathsf T}$ factorization. Write each positive diagonal $a/b$ as $(ab)/b^2$ and split the binary digits of $ab$ into integer squares. A bit in an odd position uses two equal squares. The resulting rectangular rational basis has rank $m$, polynomially many rows, and exactly the required Gram matrix. Clear a common denominator for the basis and the target. The Voronoi algorithm counts cosets, facets and recursive subproblems in the lattice span, using rational inner products of these basis vectors. [Micciancio and Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

Now pair the first and second halves of the binary word. For halves $u,v$ of length $h$, the identity
$$
 u+X^h v=(u+v)+(1+X)^h v
$$
gives one length-$h$ problem. For $e<h$ the new bits are $u+v$ with cutoff $e$. For $e\ge h$ require $u=v$ and use $v$ with cutoff $e-h$. At each paired position add the two additive labels, take the OR of their nonzero flags, and store the cheapest compatible sum with its two witnesses. Induction uses orthogonality of the original block energy. At length one require total label zero and accumulated nonzero flag one. Either final residue bit is allowed because its cutoff is zero. Backtrack through the saved witnesses. Thus the original membership condition survives every halving. The local tables and the fewer than $d$ pair merges together cost
$$
 d\big(M^2 2^{O(m)}+O(M^4)\big)\operatorname{poly}(S).
$$
The overideal enumeration below costs $\operatorname{poly}(M,S)$. To dispense with a supplied cap, double a budget $k$ starting at two. Try each dyadic $m\le k$ and indices through $2^{\lfloor k-m\rfloor}$, stopping as soon as a chart succeeds. At $m=n$ the trivial one-block chart $E=I$ uses ordinary exact SVP, so this search always terminates. Through the first successful budget the cost is $2^{O(\min(m+\log_2 M))}\operatorname{poly}(S)$, with the minimum over actual admissible charts including the trivial one. For $m+\log(2M)=O(\log n\,\log^* n)$ the total is $n^{O(\log^* n)}\operatorname{poly}(S)$. This extends the repeated-root transfer to a recovered isometry chart with an arbitrary ground ideal and its inherited trace metric. [Repeated-root transfer and reconstruction](RAMIFIED_BLOCK_TRANSFER.md#the-algorithm)

The [finite recurrence replay](../code/experiments/wide_isometry_fold.py) compares backtracked witnesses against complete original-coordinate searches in two degree-eight cases. With block Gram $\left(\begin{smallmatrix}2&2\\2&4\end{smallmatrix}\right)$, exponent three and residual index 97, the joint minimum is 16. Dropping the binary divisibility check gives eight. Dropping the additive residue gives four.

### A certified distortion of the metric

The subset construction also works in a supplied integral chart (1) when the squared metric $q$ is asymmetric. Let $D$ be a positive orthogonal block sum, each block invariant under $i$, and verify $lD\le q\le uD$ with two rational semidefinite tests, for $0<l\le u$. Choose the lightest blocks in $D$. The comparison now gives original energy at most $(2(u/l)\ell/t)q(x)$. Thus a sparsest minimum has at most $\max(1,\lceil 2(u/l)\ell\rceil-1)$ occupied blocks. Enforce the exact original form when solving each supported child. For example, for a supplied $b$ in rank one, an invariant reference weight is the relative trace mean of $\alpha b\bar b$ over $F$. Module equality and the distortion certificate can be verified in polynomial bit cost. The integral-isometry recognition test above constructs charts at distortion one. Searching over arbitrary gauges to obtain a bounded distortion incurs a separate cost.

## A direct solver for weighted graph metrics

Suppose (2) holds for a supplied or recovered ambient rank-one ideal metric. The graph input gives the embedding of a full additive lattice $L\subset I^s$, the inclusion $\pi_K I^s\subset L$, and a positive definite energy expressed as a positive rational weighted sum of the ambient squared lengths of unary rows $x_j$ and edge rows $x_i-u x_j$, $u\in\mu_{2n}$. These hypotheses can be checked in the supplied coordinates. After dividing by $a$, the metric becomes $c$ times the same weighted sum of squared coefficient lengths, and
$$
 (1+i)R^s\subset \pi_K^{e+1}R^s\subseteq L/a\subseteq R^s .
$$
The following algorithm applies to any given additive sublattice of $R^s$ containing $(1+i)R^s$, including arbitrary additive codes modulo $1+i$.

For every proper field span of chosen rows, their homogeneous kernel has a nonzero vector $v$ with entries roots of unity or zero. Propagate root ratios on each connected component of the chosen edge graph. A unary row or an inconsistent cycle forces that component to zero. A proper span leaves a free component. Set $v$ to its propagated phases there and to zero elsewhere. This includes self-loops, which either impose zero or give the zero equation. Now $(1+i)v$ is a feasible comparison vector. Every row on $v$ is zero, a root, or a difference of two roots, of squared coefficient length at most four. On $(1+i)v$ all row energies are at most eight.

Keep each comparison as an incumbent. If a minimum is strictly better, some row outside the current span has strictly smaller squared output than its value on the comparison. Enumerate that row and its outputs of squared length at most seven, and extend the independent equations. After $s$ rows, solve over $K$ and verify the original lattice and energy. Equality is covered by the incumbent. Each ball has at most $(2n+1)^7$ words and the depth is at most $s$. Identical row types can be grouped, leaving $O(ns^2+s)$ types. The resulting cost is $(ns)^{O(s)}\operatorname{poly}(S)$, in particular $n^{O(s)}\operatorname{poly}(S)$ for fixed $s$. For other supplied positive rows the independent-row search applies with their actual comparison output bounds. The original inclusion $\pi_K I^s\subset L$ gives $[I^s:L]\le2^s$, while the more general code modulo $1+i$ may have exponential index even for fixed $s$. [Independent-row search](KERNEL_ROW_SEARCH.md#the-comparison-that-supplies-the-next-row)

## Finite-index overideals and an index obstruction

Fix an index cap $M$. Enumerate all $E\supset I$ of index at most $M$ as $E=A^{-1}I$, with $A$ integral and $N(A)\le M$. There are $O(M^2)$ such ideals and the enumeration costs $\operatorname{poly}(M,S)$. Multiply the metric on each $E$ by $[E:I]^2$ if needed to restore integrality, and undo this scaling in all reported lengths. [Overideal enumeration](HIDDEN_DIAGONAL_DOMINANCE.md#searching-finite-index-overcharts)

If a full-tower chart $E=a\pi_K^eR$ succeeds, the homomorphism $u\mapsto a(1+i)u\bmod I$ from $R$ to $E/I$ has image of size at most $M$. Put $T$ equal to its kernel and choose the least integer $t$ with $|B_n(t)|>M$, where $B_n(t)$ is the coefficient ball of squared radius $t$. Two words in the ball coincide modulo $T$, yielding $0\ne\xi\in T$ with $|\xi|^2\le4t$. Thus $(1+i)\xi$ lies in $I/a$ and has squared norm at most $8t$. Every minimum in $I/a$ lies in this ordinary coefficient ball because its metric is the scalar $c$ times coefficient energy. Enumerate $B_n(8t)$, enforce $az\in I$, and compare original energies. The smaller ball has at most $(2n+1)M$ words by taking one signed-unit step from $B_n(t-1)$. The coefficient-ball decomposition covers $B_n(8t)$ by sums of at most 82 words from $B_n(t)$. This gives deterministic $\operatorname{poly}(M,S)$ time for exact original SVP whenever a chart is found, including the cost to find it. An empty search certifies absence of a full-tower overideal within the cap. [Finite-image bound and ball decomposition](KERNEL_ROW_SEARCH.md#constructing-the-comparison-vectors-with-all-congruences-retained)

There is an input-only obstruction even to a partial jump. Use the original metric and let $D=\sum_{j=0}^{d-1}\tau^jP_I$. Any overideal $E$ admitting that integral isometry has $\tau P_E=P_E$, so $P_I\subseteq D\subseteq P_E$. Consequently
$$
 [D:P_I]\mid [P_E:P_I]=[E:I]^2.
$$
For a native split-prime ideal $\mathfrak p=\ker(f\mapsto f(\omega)\bmod p)$ in coefficient metric, $P_{\mathfrak p}=\mathfrak p\bar{\mathfrak p}$. When $n\ge4$ and the jump is nontrivial with $m\ge2$, $\tau$ is neither identity nor complex conjugation. Complete splitting gives two disjoint prime pairs for $P_{\mathfrak p}$ and $\tau P_{\mathfrak p}$, so $D=R$ and $[D:P_{\mathfrak p}]=p^2$. Hence $p\mid[E:\mathfrak p]$. This lower bound is attained by $E=R$, of index $p$, and can be exponential in $n$ on the native family. [Native split-prime family](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

### What repeated support cuts see on the dense prime family

Let $2^{n/4}\le p<2^{1+n/4}$ and take the original coefficient metric. The support-count inequalities above accept **every** point of the original ideal of squared length at most $n/10$, simultaneously for all overideals admitting these integral isometries. This ball contains a shortest vector for all sufficiently large $n$. Indeed the binary words of weight $r=\lfloor n/20\rfloor$ number $2^{(H_2(1/20)+o(1))n}>p$, where $H_2$ is binary entropy. Two have the same residue and yield a nonzero difference of squared length at most $2r\le n/10$.

For a nontrivial jump write $M=[E:\mathfrak p]$. We proved $p\mid M$. For $m\ge4$, the number of blocks is $d\le n/4\le\log_2 M$, so every support fits. For $m=2$ the same holds whenever $M\ge2^{n/2}$. In the remaining case use the exact Gaussian chart (2). Its squared covolume is $(p/M)^2=c^n4^e$, where $0\le e<n/2$. Thus $(1/c)^{n/2}=2^e M/p$ is an integer. The positive rational $1/c$ must itself be integral. Since $M<2^{n/2}$ and $p\ge2^{n/4}$, it is strictly less than $2^{3/2}$ and at most two. For $x\in\mathfrak p$, $x/a\in R$ has ordinary squared coefficient length $q(x)/c$. Every occupied Gaussian block consumes at least one unit of this length. Therefore $t\le2q(x)\le n/5<\log_2 M$. The inequalities for both individual and simultaneous cuts hold throughout the ball. The identity jump has only one block. This calculation concerns support counts in exact isometric charts. The residue condition in the block-table algorithm can distinguish points inside the same supports.

One can find all potentially stronger support tests on this family without enumerating the $p$ residues. In the remaining Gaussian case write $a=\rho u$ with $\rho=1$ when $c=1$ and $\rho=(1+i)^{-1}$ when $c=1/2$. Then $u\bar u=1$. At any odd prime $Q$, the inclusion $\mathfrak p\subset E$ implies $v_Q(u)\le v_Q(\mathfrak p)$. The paired valuations of $u$ are opposite, and its unique dyadic valuation is zero. Hence $(u)=R$ or $(u)=\mathfrak p/\bar{\mathfrak p}$. In the first case $u$ is a root of unity. In the second case one prescribed-generator test on $(\mathfrak p/\bar{\mathfrak p},1)$ constructs $u$ if it exists, up to roots. Multiplication by a root permutes the Gaussian blocks, and multiplication by $\rho$ preserves their support. For each successful $u$, the overideal $uR\supseteq\mathfrak p$ already has $e=0$ and the smallest possible index $p$. Its all-minimum bound $2^t\le2p$ implies every support-count bound from the same block decomposition. Thus at most two computable Gaussian block decompositions exhaust all these tests. Moreover $x/u$ belongs to $\mathfrak p$ or $\bar{\mathfrak p}$ and has squared coefficient length $q(x)$, so $t\le q(x)$. All input points through $\lfloor\log_2 p\rfloor$ pass both.

This also bounds what a tree made solely of these support cuts can accomplish. Subtract one fixed word from every word in the largest residue class among the weight-$r$ binary words used above. This gives at least
$$
 \binom nr/p=2^{(H_2(1/20)-1/4+o(1))n}
$$
distinct input points through squared length $n/10$. All pass every one of the support-count tests. At each kernel split, each such point in the parent belongs to at least one child. On the dense family with $\mu(\mathfrak p)>n/64$, a $k$-dimensional subspace contains at most $(1+2\sqrt{64/10})^k<7^k$ such points for $k>0$. This follows by packing disjoint balls of radius $\sqrt{\mu(\mathfrak p)}/2$ about them inside the subspace. A zero-dimensional leaf contains only zero. Consequently any cover obtained by these cuts alone whose leaves all have dimension $o(n)$ needs $2^{\Omega(n)}$ leaves. This is a bound on the whole support cover. A search that discards branches using their actual energies or joint residues makes an additional test.
