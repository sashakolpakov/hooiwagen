# Exact search in an intersection of two cubic lattices

A native split-prime ideal is exactly an intersection of two rational cubic lattices. Every dyadic residue class has an exact, inexpensive nonzero minimum in either lattice separately. Matching these classes gives an exact shortest-vector algorithm whose cost is charged to the total surviving width. On dense native inputs that width can already be exponential below the optimum.

Let $n\ge4$ be a power of two, $K=\mathbb Q(\zeta_{2n})$, $R=\mathbb Z[\zeta_{2n}]$, $\pi=1-\zeta_{2n}$, and use squared coefficient norm $q$. Let $p$ be an odd prime, $\omega\in\mathbb F_p$ have order $2n$, and

$$
 P=(p,\zeta-\omega)=\{x\in R:x(\omega)=0\bmod p\}.
$$

## The two cubic lattices

Choose an even integer $t\equiv\omega\pmod p$ with $v_p(t^n+1)=1$. Start at the even lift $0<t_0<2p$ and replace it by $t_0+2p$ if $p^2\mid t_0^n+1$. The derivative $nt_0^{n-1}$ is nonzero modulo $p$, so the second lift has valuation one. Put

$$
 N=t^n+1,\qquad a=N/p,\qquad
 b=\frac{\zeta-t}{\bar\zeta-t}\frac1a .                 \tag{1}
$$

The integer $a$ is odd. At every complex embedding $|b|=1/a$, so multiplication by $b$ is a similarity and $bR$ has an orthogonal basis of squared length $1/a^2$. We have the exact ideal equality

$$
                         P=R\cap bR.                   \tag{2}
$$

Indeed, write $A=(\zeta-t)R$. At $p$, its only nonzero valuation is one at $P$. The $p$-part of $bR$ therefore has valuations $+1$ at $P$, $-1$ at $\bar P$, and zero elsewhere. If $\ell\ne p$ divides $N$, then $v_{\mathfrak q}(A)\le v_\ell(N)$ at every prime above $\ell$, and

$$
 v_{\mathfrak q}(bR)
 =v_{\mathfrak q}(A)-v_{\mathfrak q}(\bar A)-v_\ell(N)\le0.
$$

Intersecting with $R$ keeps exactly the positive valuation at $P$.

Set $S=R+bR$. The standard sum/intersection index identities give

$$
 [S:bR]=p,\qquad [S:R]=pa^n,\qquad N(S)=\frac1{pa^n}.
$$

Both indices are odd. Consequently, for every $j\ge0$, the natural maps identify

$$
 R/\pi^jR\ \cong\ S/\pi^jS\ \cong\ bR/\pi^jbR,       \tag{3}
$$

a common set of $2^j$ tags. This follows locally at the unique prime above two, where all three ideals agree.

## Exact affine decoding of one tag, including nonzero vectors

Represent a tag by $r\in R$. Its two cosets are

$$
 r+\pi^jR,\qquad b(s+\pi^jR),                         \tag{4}
$$

where $s$ can be computed with polynomial-bit arithmetic. Explicitly,

$$
 c=pb^{-1}=-(\bar\zeta-t)\sum_{i=0}^{n-1}t^{n-1-i}\zeta^i\in R.
$$

Choose an integer $u$ with $pu\equiv1\pmod {2^{\lceil j/n\rceil}}$ and take $s=ucr$. Then $bs-r=(pu-1)r\in\pi^jR$, as required. At $j=0$ any representatives suffice.

Here is an exact decoder for $r+\pi^jR$. Write $j=nq+e$, $0\le e<n$. As ideals, $\pi^nR=2R$, so

$$
 \pi^jR=2^q\pi^eR,\qquad 2R\subseteq\pi^eR.
$$

Write $x=r+2^qz$. Membership is equivalent to the binary coefficient word $v=z\bmod2$ belonging to

$$
 C_e=\{v\in\mathbb F_2[X]/(X+1)^n:(X+1)^e\mid v\}.
$$

For each coefficient position and each bit $v_i$, the allowed integer coefficients of $x$ form

$$
                 r_i+2^qv_i+2^{q+1}\mathbb Z.
$$

Store its least squared coefficient cost for each nonzero flag. A zero coefficient has flag zero and is available only when the progression contains zero. For flag one, use the nearest nonzero integer in the progression, choosing either of $\pm2^{q+1}$ if it contains zero. These costs and witnesses require only integer division.

Decode the repeated-root constraint recursively. At length $2h$, write the binary word $u+X^hv$ and use

$$
 u+X^hv=(u+v)+(1+X)^hv.
$$

If $e<h$, the new word is $u+v$ with cutoff $e$. At each paired position minimize over the two bits with their prescribed XOR, add their costs, and OR their nonzero flags. If $e\ge h$, require $u=v$ and recurse on $v$ with cutoff $e-h$. At length one the cutoff is zero and either bit is allowed. Select final flag one for the nonzero minimum, retaining backpointers throughout. This computes the actual affine minimum even for the zero tag, without returning the forbidden zero vector. The pair merges use $O(n)$ arithmetic operations and polynomial-bit costs. The second coset in (4) is decoded identically and its energy is divided by $a^2$. [Repeated-root transfer](RAMIFIED_BLOCK_TRANSFER.md)

## An exact algorithm charged to total width

For an integer threshold $B\ge0$, retain a common tag precisely when both cosets (4) have nonzero minima at most $B$. Refine by the two children represented by $r$ and $r+\pi^j$ at the next level. Every actual $0\ne x\in P$ with $q(x)\le B$ survives along its entire tag path. Test each returned vector in the original ideal. This requires integral coefficients and zero evaluation at $\omega$.

With this membership check the search can stop at $J=nh$ as soon as $2^h>2\sqrt B$. Distinct points of the same $R$-tag then differ by a nonzero point of $2^hR$, so at most one is in the ball. The first cube's answer and the membership check decide the entire tag. At $n=4,p=17,\omega=2$ the second cube discards 88 further tags at the last infeasible threshold of four. The exact minimum is five. At $n=4,p=41,\omega=3$ it discards none at threshold six. All 232 surviving terminal points fail the original constraint. The exact minimum is seven. Both minima and the infeasible calls were independently checked by enumerating the finite integer balls. [Exact tree replay](../code/experiments/symmetric_intersection_search.py)

One can also decide using only coincidence of the two representatives at a finer resolution. Norm AM--GM for the fractional ideal $S$ gives

$$
 \lambda_1(S)^2\ge N(S)^{2/n}=\frac1{a^2p^{2/n}}.
$$

Choose $J=nq_*$ with

$$
                         4^{q_*}>4Ba^2p^{2/n}.        \tag{5}
$$

The comparison is exact by raising positive quantities to the $n$th power. Then $\lambda_1(\pi^JS)>2\sqrt B$. Two points of energy at most $B$ in the same common tag must coincide, because their difference belongs to $\pi^JS$. Thus every retained tag at level $J$ gives a genuine nonzero point of $P$, and an empty level certifies infeasibility.

Fix an integral upper bound $U\ge\mu(P)$ and choose $J$ using $U$ in (5), for every threshold call. One may always take $U=p^2$. On the native interval below, the binary cube also proves $U=n$ for sufficiently large $n$. Define

$$
 W(B)=\sum_{j=0}^J |\mathcal T_j(B)|,
$$

where $\mathcal T_j(B)$ is the complete retained tag set at level $j$, regardless of early success. This width is monotone in $B$. Binary refinement examines at most $1+2W(B)$ tags. The deterministic decision cost is therefore $(1+W(B))\operatorname{poly}(S_{\rm in}+J)$, with memory controlled by the largest level width. Here $S_{\rm in}$ denotes the bit length of the input including its expanded ideal presentations.

Exact optimization can pay the width at the optimum instead of a larger threshold. Cap each decision call after a supplied budget of retained tags, returning CAP on overflow. Its non-NO predicate is $(B\ge\mu(P))$ or $(W(B)>T)$. Double $T$ and binary-search the first non-NO threshold. Accept only an actual YES at that threshold and a completed NO just below it. Once $T\ge W(\mu(P))$, this returns the true minimum. Geometric budget summation gives total $(1+W(\mu(P)))\operatorname{poly}(S_{\rm in}+J)$. The width need not be small. [The same capped-search logic](JOINT_SYNDROME_SEARCH.md#a-total-bound-at-the-optimum)

All heights are charged. The construction has $\log a=O(n\log(2p))$, and (5) permits $J=O(n\log a+n\log(U+1)+\log p)$. Coefficients of tag representatives and powers of $\pi$ have polynomial bit length in these quantities. Neither the decoder nor the width bound treats $2^j$ tags as a unit-cost operation.

## Exponential false width, including jumps

Assume now $2^{n/4}\le p<2^{1+n/4}$ and take a dense native prime with $\mu(P)>n/64$. Such primes exist with density tending to one in the specified progression. At $B=\lfloor n/64\rfloor$ the decision problem is NO. [Dense native family](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

For $j\le n$, every tag of $R/\pi^jR$ has a binary representative on the first $j$ coefficient positions, of energy at most $j$. More generally, put $K=\lfloor B\rfloor\le n$. For every $j$, the integer cube has at least $2^{\min(j,K)}$ distinct tags with representatives of energy at most $B$. For $j\ge K$, use all binary words on the first $K$ positions. These are already distinct modulo $\pi^KR$, by reduction modulo two and degree. Discarding the zero tag leaves nonzero representatives.

The fine cube also has many short representatives. Write $j=nq+r$, $0\le r<n$. Since $2^{q+1}R\subseteq\pi^jR$, reduce each coefficient modulo $2^{q+1}$ to absolute value at most $2^q$. Every fine-cube tag therefore has a representative of squared length at most

$$
                              \frac{n4^q}{a^2}.
$$

Nonzero tags force nonzero representatives. It follows that

$$
 |\mathcal T_j(B)|\ge2^{\min(j,\lfloor B\rfloor)}-1
 \quad\hbox{whenever}\quad
 n4^{\lfloor j/n\rfloor}\le Ba^2.                    \tag{6}
$$

In particular the false width is $2^{\Omega(n)}$ already at $j=\lfloor B\rfloor$, although no desired vector exists. The same lower bound applies at the true optimum, by monotonicity. It uses exact individual CVP values, including the original nonzero condition.

Equation (6) also addresses jumping levels. The even nonzero lift satisfies $|t|\ge2$, hence $a>2^{3n/4-1}$. For $B=\Theta(n)$ the exponential plateau extends through levels of size at least $(3/4)n^2-O(n)$. A jump landing in this range still has exponentially many retained tags. An explicit jump costs at least the number of tags it lists.

The implementation stops earlier, at uniqueness in $R$. If $h$ is least with $4^h>4B$ and $B\ge1$, then $4^h\le16B$. For the fine cube the estimate $n4^q/a^2$ also bounds its least *nonzero* cost on the zero tag, since one coefficient $2^{q+1}$ suffices and $n\ge4$. Thus $a^2\ge16n$ makes the second cube accept every tested tag up to this earlier stop. This holds on the growing native interval for the explicit lift (1). The smaller-scale degree-four example above shows that the second cube can genuinely discard tags on other inputs.

Finally the cheap cube CVP profile contains exactly the original residue information. For $x\in R$, set $s=x(\omega)$ and $\kappa=\omega^{-2}-1$. The coefficient vector of $b^{-1}x$ modulo $R$ is

$$
 \frac{\kappa s}{p}(1,\omega^{-1},\ldots,\omega^{-n+1})\bmod\mathbb Z^n.
$$

Consequently

$$
 \operatorname{dist}(x,bR)^2
 =\frac1{a^2}\sum_{i<n}\operatorname{dist}
       (\kappa s\omega^{-i}/p,\mathbb Z)^2
 <\frac{n}{4a^2}.
$$

It is exactly computable pointwise and vanishes precisely when $s=0$. Cheap evaluation of this nonlinear predicate does not supply a cheap optimizer over short integer words. An odd subfield tag above $p$ still has residue field $\mathbb F_p$, since $p$ splits completely. At auxiliary primes away from $p$, the localization of $P$ equals that of $R$. The total-width theorem leaves open an implicit global matching or transport operation with a proved small cost.

## Common moments on the exact native energy shell

Let $n\ge128$ be a power of two, $R=\mathbb Z[\zeta_{2n}]$, $\pi=1-\zeta_{2n}$, and $q(x)$ the squared Euclidean norm of the power-basis coefficients. Let $P$ be a degree-one prime above a completely split odd rational prime $p$. Put $B=d=n/64$, an even power of two. A level-$j$ tag is a class in $P/\pi^jP$. For $j\ge1$ call a tag even if it maps to zero in $P/\pi P$.

For **every even tag at every level $1\le j\le B$**, each full isometric overideal $E\supset P$ admits a finite distribution of nonzero points compatible with that tag such that, in the original real coefficient coordinates,

$$
q(X)=B\quad\text{on every outcome},\qquad
\mathbb E X=0,\qquad
\mathbb E[XX^{\mathsf T}]=\frac Bn I_n.
$$

Every odd tag also has a nonzero representative of energy at most $B$ in each chart. Thus all tags survive independent minimum-energy tests through level $B$. All $2^{B-1}$ even final tags and every ancestor of each also survive the stronger test requiring common first and second moments on the exact shell. These assertions hold for any number of charts, including charts chosen from the prefix being tested. They apply in particular to native instances with $\mu(P)>B$.

**Normalization.** By the [full-tower classification](ISOMETRY_TOWER_RECOGNITION.md#the-full-tower-through-one-generator-test), $E=a\pi^eR$ with $a\bar a=c\in\mathbb Q_{>0}$ and $0\le e<n/2$. Use $i=\zeta_{2n}^{n/2}$ and put $b=a(1+i)^{-v_2(c)}$. Since $v_\pi(a)=nv_2(c)/2$ and $v_\pi(1+i)=n/2$, the cube $E_0=bR$ has dyadic valuation zero and the same odd valuations as $E$. From $P\subset E$ it follows that $P\subset E_0\subset E$. The inclusion $P\subset E_0$ has odd index and induces an isomorphism $P/\pi^jP\to E_0/\pi^jE_0$ for every $j$. Points representing the latter class also represent its image in $E/\pi^jE$. If an exact $P$-tag is extended as a homomorphism to $E$, its restriction to $E_0$ is the canonical one, since $E_0/P$ has odd order and the tag group is a $2$-group.

Write $c_0=b\bar b\in\mathbb Q_{>0}$. The containment $P\subset bR$ gives $v_Q(b)\le0$ at every odd prime $Q$ except possibly $P$. At every odd rational prime $\ell$ one can choose a prime $Q\mid\ell$ with $Q,\bar Q\ne P$. For $\ell=p$ this uses complete splitting and $n\ge4$. Thus $v_Q(c_0)=v_Q(b)+v_{\bar Q}(b)\le0$. Its dyadic valuation is zero, so $c_0=1/h$ for an odd positive integer $h$. In physical coefficient coordinates multiplication by $b$ is $\sqrt{c_0}$ times an orthogonal map, by the normalized trace inner product.

**Construction on the shell.** Transfer the prescribed tag to $E_0$, divide by $b$, and choose any lift from level $j$ to level $d$ in $R$. Since $d$ is a power of two and $d\le n$,

$$
R/\pi^dR=\mathbb F_2[X]/(X^d+1).
$$

Indeed $2\in\pi^dR$ and $(1-X)^d=1+X^d$ in characteristic two. A level-$d$ class therefore prescribes the parity $r_t$ of the coefficient sum in each group of positions congruent to $t\bmod d$, for $0\le t<d$. Each group contains $\ell=n/d=64$ positions. The sum of the $r_t$ modulo two equals the original level-one tag, since reduction at $\pi$ sends $X$ to $1$ and the odd-index identification preserves zero modulo $\pi$.

For an even tag, the number of groups with $r_t=0$ is even. Prescribe squared norm $h$ in each group with $r_t=1$. Choose a uniform half of the groups with $r_t=0$ to have squared norm $h+1$ and give the rest squared norm $h-1$. Every prescribed integer is nonnegative and has parity $r_t$. By the four-square theorem each is the squared norm of an integer vector in that group. Fill the other positions with zeros and independently apply a uniform permutation and independent coordinate signs in each group. For every integer vector the sum of its coordinates and its squared norm have the same parity, so every word still has the prescribed tag.

The total squared norm is $dh$ for every word. Each group has expected squared norm $h$, and signed permutation gives each coordinate mean zero and second moment $h/\ell$ with all off-diagonal moments zero. Multiplication by $b$ therefore gives exact energy $d$, mean zero and second-moment matrix $(1/\ell)I_n$ in the original coordinates. The positive energy ensures every outcome is nonzero.

For an odd tag the number $k$ of groups with $r_t=0$ is odd. Give $\lfloor k/2\rfloor$ of these groups squared norm $h+1$ and the other groups of even parity squared norm $h-1$. The resulting energy in $E_0$ is $d-c_0$, strictly positive and at most $B$. Choosing instead between $\lfloor k/2\rfloor$ and $\lceil k/2\rceil$ with equal probability and taking a uniform subset of that size gives the same common moments as above, with energies $d\pm c_0\le B+1$.

Finally, the projection from level $B$ to level one has fibers of size $2^{B-1}$. Every positive-depth ancestor of an even final tag is even. The root accepts its shell witnesses as well. The distributions for different charts may use different points. Their common moments certify feasibility of the separate chart moment constraints even when the original intersection has no nonzero point through energy $B$. The proof uses the four-square theorem only for existence.

## An exact profile cut on the original prefix

A profile can test the original intersection and its chosen dyadic prefix together. In the native ideal $P$, write a nonempty prefix $P\cap(r+\pi^jR)=f_0+U\mathbb Z^n$. Its translation lattice is $\pi^jP$, since $P$ is coprime to $\pi$. Integer linear algebra computes $f_0,U$. Let $F(z)$ be the integer coefficients of $(f_0+Uz)\overline{(f_0+Uz)}$, including the energy coordinate, and let $F_0=F(0)$. The exact affine integer span of all these profiles is $F_0$ plus the integer span of

$$
\begin{aligned}
v_i&=F(e_i)-F_0,\\
w_i&=F(2e_i)-2F(e_i)+F_0,\\
w_{ik}&=F(e_i+e_k)-F(e_i)-F(e_k)+F_0\qquad(i<k).
\end{aligned}
$$

Each generator is an integer combination of differences of actual values. Conversely, quadratic expansion gives

$$
F(z)=F_0+\sum_i z_i v_i+\sum_i {z_i\choose2}w_i+\sum_{i<k}z_i z_k w_{ik},
$$

including for negative $z_i$. Slice the affine lattice at the requested energy by Smith reduction. The construction uses $O(n^2)$ profile evaluations and polynomial bit time in the lattice and prefix description, including the bit length of $\pi^j$. The resulting slice contains every actual profile of that energy on the prefix. A Smith separator can reject a trial outside it. Realization of a profile in the slice still requires a vector. [Affine profile separation](ARTIFICIAL_SYMMETRY_CUTS.md#constructing-the-cut-for-general-input-lattices)

**A depth-two rejection at the true minimum.** For $f=r+\pi^j u$ the three terms in $f\bar f-r\bar r$ show that

$$
 f\bar f\equiv r\bar r \pmod{\pi^{\,j+\min(j,v_\pi(r))}},
$$

with exponent $2j$ for $r=0$. This congruence holds on the entire affine profile span. For the zero prefix at depth two it requires $f\bar f=0\bmod\pi^4$. In $R/\pi^4R=\mathbb F_2[X]/(X^4+1)$ the expression $X^k+X^{-k}$ vanishes for even $k$ and equals $X+X^3$ for odd $k$. At every even energy $E$ the zero prefix therefore imposes the additional bit

$$
\sum_{k\ {\rm odd}}c_k=0\bmod2,\qquad
f\bar f=E+\sum_{k=1}^{n/2-1} c_k(\zeta^k+\zeta^{-k}).
$$

Take $n=128$, $p=8407134721$, $\omega=1024772299$, so $2^{n/4}\le p<2^{1+n/4}$. Trial division verifies primality and $\omega^n=-1\bmod p$ verifies the order $2n$. The search starts from these three integers and inspects the first four shells. Every genuine profile must satisfy the unconditional bounds

$$
E+\sum_{k=1}^{63}(\omega^k+\omega^{-k})c_k=0\bmod p,\qquad
\|c\|_1\le {E\choose2}.
$$

The inequality follows by bounding the off-diagonal terms by $\sum_{i<k}|f_i f_k|$ and using $\sum_i|f_i|\le E$. Index all signed coefficient vectors in the $63$-dimensional integer $\ell_1$ ball of radius three by their residues. There are $341503$ records in $341483$ occupied keys. Every vector of $\ell_1$ norm at most six is a sum of two records. For each $E=1,2,3,4$ scan the keys for complementary residues, combine the pairs, deduplicate, and apply the energy-specific bound. The scans inspect respectively $20,34,0,34$ ordered record pairs. No profile survives at energies one through three. The complete list at energy four is

| Nonzero lags $k$ | Coefficients $c_k$ in that order |
| --- | --- |
| $11,26,36,47,55,62$ | $-1,1,1,-1,1,1$ |
| $10,26,31,40,50$ | $1,1,-1,2,-1$ |

Both profiles have odd sum on the odd lags. The extra bit rejects the **entire zero prefix through energy four**. At this prefix every full isometric overideal nevertheless admits common shell-four moments by taking four groups of 32 coordinates in the exact-shell construction. The first profile is realized by the minimum recovered below.

**Recovery from the input.** Double the depth $j$ from one through 128. A tag records the $j$ parity bits of the coefficient groups modulo $j$. Refining a parent of weight $w$ selects one of two child positions for each odd group. Select both child positions in any additional subset of at most $\lfloor(4-w)/2\rfloor$ even groups. These are exactly the low-weight refinements of the parent. For each, compute $r\bar r$ and compare with the two computed profiles modulo $\pi^{\min(n,2j,j+v_\pi(r))}$, using $X=1+\pi$ in characteristic two. At the root use the even level-one tag forced by energy four. Keep only children passing at least one profile test.

| Depth | Ordinary shell-four tags | Child masks tested | Masks retained |
| ---: | ---: | ---: | ---: |
| 2 | 2 | 2 | 1 |
| 4 | 8 | 4 | 4 |
| 8 | 99 | 48 | 16 |
| 16 | 1941 | 256 | 32 |
| 32 | 36457 | 512 | 64 |
| 64 | 637393 | 1024 | 128 |
| 128 | 10668001 | 2048 | 256 |

Before the last level the ordinary cube admits precisely the tags of even weight at most four. For weight two take one signed unit per odd group and add two units at unused positions in a single group. Such positions exist at each tabulated depth below 128. For weight four take one unit per odd group, and for weight zero take one coefficient of magnitude two. At the last level, a point on shell four either has four coefficients in $\{\pm1\}$ or one coefficient in $\{\pm2\}$. A weight-two mask has no such lift.

The search tests $3894$ child masks in total. From the complete parity masks it constructs $4096$ signed coefficient words and checks each at the original root $\omega$ modulo $p$. Exactly $256$ pass. The lexicographically first sparse word is $-1+\zeta^{11}+\zeta^{47}+\zeta^{73}$. Direct expansion gives the first profile in the table above. Every output is a scalar root rotation of this word, and all $256$ rotations are present. The earlier empty shells prove optimality. The refinement takes its profiles from the residue table and recovers a witness without a supplied support. The certificate uses the displayed congruence consequence of the affine span and needs no profile factorization. The counts concern this instance at energy four. The table size and the number of surviving branches at growing energy remain open. [Exact replay](../code/experiments/intersection_profile_cut.py)
