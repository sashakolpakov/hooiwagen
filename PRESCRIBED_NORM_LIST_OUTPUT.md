# Large fibers of a prescribed Hermitian value below the Minkowski cap

Let $K_n=\mathbb Q(\zeta_{2n})$, $R_n=\mathbb Z[\zeta_{2n}]$, with $n$ a power of two. Write $q_0(x)=\operatorname{Tr}_{K_n/\mathbb Q}(x\bar x)/n$. In its power basis $R_n$ is the ordinary integer cube, with squared minimum and squared determinant scale both one.

**Theorem.** There is a deterministic, polynomial-in-$n$ construction of infinitely many $R_n$ and totally positive targets $h$ such that

* $h$ generates $K_n^+$ and the ratio of its largest to smallest conjugate is below nine.
* Every $x$ with $x\bar x=h$ has $q_0(x)=n^{o(1)}$. The cofactor parameter $X=|N_{K_n^+/\mathbb Q}h|$ satisfies $\log X=o(n\log n)$.
* The number of distinct integral representations, even after identifying scalar root rotations, exceeds $\exp((\log n)^C)$ for every fixed $C$ along this family.

Thus explicit enumeration of every representation can exceed quasipolynomial time below both numerical bounds $q_0(x)\le n$ and $X^{2/n}\le n$ that hold for a shortest word on the cube. The construction gives a witness directly and its words lie strictly above the actual minimum. The earlier nonuniform reduction for **decision**, also on the cube, uses different targets and gives $\log X=O(n^2\log n)$. [Decision reduction and its scope](PRESCRIBED_NORM_HARDNESS.md) · [Prescribed-norm algorithm for $X^{2/n}<2$ with fixed slack](DYADIC_NORM_COMPLETION.md)

## A collision count with integral witnesses

First work in degree $m=2^j\ge4$. We use the group of polarized ideal classes $W_m$. Its elements are pairs $(A,w)$ with $A$ a fractional ideal, $w$ totally positive, and $A\bar A=wR_m$. Pairs differing by $(zR_m,z\bar z)$ represent the same class. In particular an ideal of the form $A\bar A^{-1}$ has trivial class with polarization one precisely when it has a generator of absolute square one. The forgetful map to the ordinary class group has kernel of order at most $2^{m/2}$, since the remaining positive real units are taken modulo norms of units, which include the squares of all real units. Dirichlet's unit theorem bounds the number of real unit square classes by $2^{m/2}$.

The coarse bound $|W_m|\le 2^{4m}m^m$ suffices. Minkowski's ideal-class bound gives an integral representative of norm at most $2^m m^{m/2}$ in every class, using $|\operatorname{disc}(K_m)|=m^m$. The number of ideals of norm at most $T$ is at most $T^2\zeta_{K_m}(2)\le T^2\zeta(2)^m$. These estimates give the claimed bound including the unit factor.

Take $t=8(1+\log_2 m)$ distinct primes $p_i\equiv1\bmod 2m$ of polynomial size in $m$. To find them uniformly, choose an auxiliary prime $t<\ell<2t$ and reserve $t$ distinct nonzero residues modulo $\ell$. Combine each residue with $1\bmod 2m$ by CRT and scan for the first prime in that progression. Linnik's theorem bounds it by $O((2m\ell)^L)$ for an absolute $L$. Even trial division makes all searches deterministic and polynomial in $m$. The separate residues force distinct primes. [Quantitative least-prime theorem](https://arxiv.org/abs/0906.2749)

Let $H=\prod_i p_i$. Above each $p_i$ choose one ideal $Q$ in each conjugate pair and use its polarized charge $(Q/\bar Q,1)$. There are $k=tm/2$ pairs in total. Map binary strings of length $k$ to the products of their charges. If the fiber sizes are $s_a$, then $\sum_a s_a^2\ge 2^{2k}/|W_m|$. A difference $\delta$ between two strings has entries in $\{-1,0,1\}$ and comes from at most $2^k$ ordered pairs. Consequently at least
$$
                    2^k/|W_m|\ \ge\ 2^{3m\log_2 m}
$$
different differences have charge zero. For each such difference choose a generator $u_\delta$ of $\prod_Q(Q/\bar Q)^{\delta_Q}$ with $u_\delta\bar u_\delta=1$. Then $H u_\delta\in R_m$, since $H$ has valuation one at every prime that can be a pole. All these words have absolute square $H^2$. Distinct differences give distinct principal ideals, and remain distinct after scalar root rotations and extension to any $R_n$ with $m\mid n$. Neither a class-group computation nor witness enumeration is necessary for producing the instance.

Choose $n=2^{j^3}$ and set
$$
       h=H^2(2+\zeta_{2n})(2+\bar\zeta_{2n})
        =H^2(5+2(\zeta_{2n}+\bar\zeta_{2n})).
$$
Multiplication of the lower words by $2+\zeta_{2n}$ gives the required representations. The conjugates are in $(H^2,9H^2)$, and $q_0(x)=5H^2$. Since $\log H=O(j^2)$ whereas $\log n=\Theta(j^3)$, $5H^2=n^{o(1)}$ and $\log X=o(n\log n)$. The number of distinct representing ideals is at least $2^{3j2^j}$, superquasipolynomial in $n$. The element $H(2+\zeta_{2n})$ is itself a known witness. Every conjugate of $h$ exceeds one, so $1$ is shorter than any of these words for every totally positive invariant metric on the cube.

As a small check, take $m=4$ and just $p=H=17$. The two conjugate pairs give nine differences. Independent integer enumeration found exactly 72 words with $x\bar x=289$, in nine rotation orbits. It enumerated the first three coefficients in $[-17,17]$, tested whether the remaining squared norm was a square, and checked orthogonality to all three nonidentity negacyclic shifts for each sign of the fourth coefficient.

## What changing the ambient ideal can accomplish

The full collection cannot be made a constant-factor minimum by passing to a nontrivial ideal, even after changing the metric. For any nonempty subset $\mathcal S$ of the constructed differences, let $b_Q=\max_{\mathcal S}\delta_Q-\min_{\mathcal S}\delta_Q$. The ideal $J\subset R_m$ generated by the corresponding $Hu_\delta$ has
$$
                 N J=H^m\prod_Q (NQ)^{-b_Q}.
$$
Indeed the minimum valuations of the generated ideal at $Q,\bar Q$ add to $2-b_Q$. Consider any higher dyadic ideal that contains all those words times the same nonzero field element $c$, in any positive invariant metric. Its intersection with $cK_m$ contains $cJ$. The metric on that subspace, divided back by $c$, has a positive lower-field weight $\gamma$ given by relative trace. The common squared length is $H^2\operatorname{av}(\gamma)$, whereas Minkowski on $J$ bounds the ambient squared minimum by $m(NJ)^{2/m}\operatorname{GM}(\gamma)$. Hence
$$
 \frac{\text{common squared length}}{\text{ambient squared minimum}}
 \ \ge\ \frac1m\prod_Q(NQ)^{2b_Q/m}
 \ \ge\ \frac1m(2m+1)^{\,2\log_2|\mathcal S|/m}.
$$
The last step uses $NQ\ge2m+1$ and $|\mathcal S|\le\prod_Q(1+b_Q)\le 2^{\sum_Q b_Q}$. The lower bound is $\exp(\Omega((\log m)^2))$ for the full collection. This rules out that particular way of transferring the example to a first-shell or constant-factor-shell list.

## An arbitrary-height decision algorithm from fixed prime ideals

Now let $I$ be any fractional $R_n$-ideal and $w\in K_n^+$ any totally positive value. Compute $D=(w)/(I\bar I)$ and reject if it is nonintegral. A solution gives $A=(x)/I$ integral and $A\bar A=D$. At a conjugation-fixed prime with $v_P(D)=2a$, absorb $P^a$ into $I$, rejecting odd exponents. Recompute $D$ after this operation. Suppose all remaining prime ideals that divide $D$ are fixed individually by $\operatorname{Gal}(K_n/K_d)$ for a dyadic $d\ge2$. With the factorization of $D$ given, **decision and one-witness search** take deterministic $d^{O(d)}\operatorname{poly}(S)$ bit operations, at arbitrary written height of $w$. When prime factorization is required it can instead be obtained in bounded-error quantum polynomial time by integer factoring and finite-field factorization. [Earlier invariant-cofactor descent](DYADIC_NORM_SUPPORT.md) · [Bounded products in the polarized class group](WITTPIC_ALLOCATION.md)

For $d<n$ choose a generator $\sigma$ of this cyclic relative Galois group. Every possible $A$ satisfies $\sigma A=A$. Thus $x/\sigma x$ generates $I/(\sigma I)$ with prescribed absolute square $w/(\sigma w)$. Check the equality of the norm ideals first. The deterministic prescribed-generator test gives one candidate, or proves none exists. All candidates differ by one of the $2n$ roots of unity. For each candidate $u$, solve $z=u\,\sigma z$ by rational linear algebra. Any nonzero solution $y$ spans the full solution space $yK_d$. On that line compute $I'=(I/y)\cap K_d$ and require $w'=w/(y\bar y)\in K_d^+$. All input, ideal and linear algebra here has polynomial bit cost. For $d=n$ use the initial data directly. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3)

The remaining degree-$d$ problem has at most $2^{4d}d^d$ polarized classes, by the same elementary bound as above. For each conjugate prime pair, the cofactor exponent ranges over $0,\ldots,e$. Form all reachable prefix products of the pair charges and merge equal polarized classes, retaining a witness for each. Equality and the final generator are the same deterministic prescribed-generator tests. The cost is at most the square of the group bound times $\sum(e+1)$ polynomial-bit operations. The sum is polynomial in the written data, since the prime norms are at least two. All representatives are bounded prefix products. Away from two the ideal $I/y$ is extended from $K_d$ because it is $\sigma$-invariant and unramified there. The odd factors of the lower cofactor ideal therefore come from contracting the given factors of $D$, and only the unique dyadic place can require a further valuation check. This also explains how the given factorization suffices. The proof retains a single representative per class; a request for every witness incurs the corresponding output cost.

For example take $I=R_n$ and $w$ a positive rational integer with prime factors at most $P$. Use the smaller of $n$ and a dyadic $d>P+1$ of size $O(P+1)$. Trial division supplies the factorization. If $p$ is an odd prime factor, $\langle p^2\rangle\bmod 2n$ contains all units congruent to one modulo $2^{v_2(p^2-1)}$, by the order of a principal unit in a power-of-two residue ring. Since $2^{v_2(p^2-1)}\le 2(p+1)\le2d$, the subgroup fixing $K_d$ lies in the decomposition group of $p$. The only dyadic prime is fixed as well. Factoring the small cyclotomic polynomial modulo $p$ can be done deterministically in time polynomial in $p,n$ by the finite-field linear algebra algorithm of Berlekamp. Thus $P=\operatorname{polylog}n$ gives a deterministic quasipolynomial decision algorithm for rational targets with unrestricted exponents, including non-square targets. This conclusion concerns smooth rational input or supplied ideal factors.

Finally the bounded-product formulation also works in reverse with an arbitrary supplied polarized target $(T,v)$. Given distinct conjugate pairs $Q_i,\bar Q_i$ and unary bounds $e_i$, put $I=T\prod_i\bar Q_i^{-e_i}$ and prescribe $v$. Its representations correspond exactly to polarized relations
$$
           [(T,v)]\prod_i[(Q_i/\bar Q_i,1)]^{a_i}=1,
           \qquad 0\le a_i\le e_i.
$$
The cofactor parameter is exactly $\prod_i(NQ_i)^{e_i}$, independently of $T$. This uniform reduction takes the prime-pair charges as input. Realizing unrelated abstract generators by such charges is a separate arithmetic requirement addressed by the advice in the earlier decision reduction.
