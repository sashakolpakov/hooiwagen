# A dense modular linear fit gives a small-field cut

Let $K=\mathbb Q(\zeta_{2n})$ have dyadic degree $n$, and let $G=\operatorname{Gal}(K/E)$ be cyclic of order $b$, with $[E:\mathbb Q]=m=n/b$. Supply integral guides $a_1,\ldots,a_d\in O_K$, with $d\ge1$, and a prime $p\equiv1\pmod{2n}$. At one place $P$ over $p$, consider the $b$ indexed rows
$$
             v_g=(ga_1,\ldots,ga_d,gy),\qquad g\in G,
$$
where $0\ne y\in O_K$ is a target. Reduction of these rows at $P$ reads the $b$ places over its contraction to $E$. Suppose there are $c_1,\ldots,c_d\in\mathbb F_p$ such that
$$
          gy\equiv\sum_{j=1}^d c_j ga_j\pmod P
          \quad\text{for at least }\beta b\text{ indices }g,
          \qquad 0<\beta\le1.                                      \tag{1}
$$
The search needs a lower bound on $\beta$. The coefficients, the agreeing sites and the choice of split fiber can all be unknown. If a union of $k$ fits covers a fraction $\eta$ of a fiber, use $\beta=\eta/k$.

Take $A\ge1$ bounding the coefficient $\ell_1$ norms of every guide and $y$ in the cyclotomic power basis. Define
$$
 C=\frac{n\log((d+1)! A^{d+1})}{\log p},\qquad
 J=\left(\frac{2^{d+2}(d+1)}{\beta^{d+1}}\right)^d .
$$
**Theorem.** If $b>2C/\beta^{d+1}$, take $j$ to be the largest power of two at most $\min(b,J)$. The single known intermediate field $E'$ with $[E':E]=j$ satisfies
$$
                         y\in\sum_{i=1}^d E'a_i.                    \tag{2}
$$
Thus an input-derived rational space of dimension at most $mdj$ contains every covered target. The same space works for every admissible fit. One may round $C,J$ upwards and the supplied density downwards. The comparison defining the large-orbit test can also be made by integer powers for rational inputs.

## From a modular fit to a dense characteristic-zero subspace

Call a subspace of $K^{d+1}$ nonvertical if projection onto the first $d$ coordinates is injective there. Equivalently, its last coordinate is a linear combination of the first $d$ on the subspace. For a matrix of rows, nonverticality says that adjoining the last column leaves the rank unchanged.

Take $d+1$ independent uniform indices in $G$, with repetitions allowed. With probability at least $\beta^{d+1}$ all rows reduce to the graph in (1). The probability that the rows span a vertical space over $K$ but a nonvertical space after reduction is at most $C/b$. Indeed, fix the shape of a tuple modulo simultaneous translation by $G$. For a vertical shape let $h$ be its augmented row rank. Its guide-only rank is $h-1$. Choose one nonzero augmented $h$-minor $z$ before translation. At every translation yielding a nonvertical reduction the augmented rank is at most $h-1$, so the corresponding conjugate of $z$ vanishes at $P$. The translates test distinct primes above $p$ because $p$ splits completely. The determinant is integral and each of its conjugates has magnitude at most $h!A^h$. Hence $|N_{K/\mathbb Q}z|\le ((d+1)!A^{d+1})^n$, allowing at most $C$ such translates. Each shape has exactly $b$ equally likely translations, including for tuples with repeated entries.

It follows that the probability of a nonvertical span over $K$ is at least $\beta^{d+1}-C/b$. Let $\delta$ be the largest fraction of indexed rows in any nonvertical subspace. A nonvertical space has dimension at most $d$. Among $d+1$ rows with nonvertical span, some row must lie in the span of its predecessors, and that preceding span is nonvertical. Conditional on the preceding rows, the probability of this event at any fixed step is at most $\delta$. A union bound gives
$$
           \delta\ge \frac{\beta^{d+1}-C/b}{d+1}
                  > \frac{\beta^{d+1}}{2(d+1)}.                    \tag{3}
$$

## A small orbit of exact subspaces

In a nonvertical space attaining $\delta$, choose a subspace $W$ maximizing $s(W)/2^{\dim W}$, where $s(W)$ counts its indexed rows. It suffices to consider spans of subsets of the finite row set. Write $w=\dim W$ and $M=s(W)$. Then $M\ge\delta b/2^d$, and $w\ge1$ since each row has a nonzero last coordinate. Every proper subspace of $W$ contains at most $M/2$ indexed rows. Consequently at least $(M/2)^w$ ordered $w$-tuples of indices give a basis of $W$, by choosing each successive row outside the previous span.

Every $G$-translate of $W$ has the same number of spanning tuples. Different translates have disjoint sets of spanning tuples, since the tuple determines its span. Among at most $b^w$ ordered tuples there is room for at most
$$
          (2b/M)^w\le(2^{d+1}/\delta)^d\le J
$$
different translates. Translate $W$ to contain the identity row $v_1$. The stabilizer $H\le G$ has index at most $J$. Choose $w$ of the guide coordinate projections giving a basis of the dual of $W$, possible by nonverticality. On $W$ the last coordinate is a **unique** $K$-linear combination of those chosen coordinates. Each automorphism in $H$ fixes the space and the coordinate positions, hence fixes its coefficients. Evaluating at $v_1$ gives $y\in\sum_i K^H a_i$. Since $G$ is cyclic of dyadic order, $K^H\subseteq E'$, proving (2). The subspace, the stabilizer and the interpolation coefficients are used only in this proof.

## Height and cost

A projective height variant applies to locally normalized rows. Put $v=(a_1,\ldots,a_d,y)$ and $I=(a_1,\ldots,a_d,y)$, allowing fractional entries. At any tested place scale each row to be integral with at least one unit coordinate. For an $h$-minor $z$ associated to indices $g_i$, its principal ideal is contained in $I_0=\prod_{i=1}^h g_i I$. A rank drop in the normalized matrix forces the prime to divide the integral ideal $(z)I_0^{-1}$. Expanding the determinant with the row embedding maxima gives
$$
              \frac{|N z|}{NI_0}\le(h!)^n H([a_1:\cdots:a_d:y])^{nh}.
$$
Thus $H([a_1:\cdots:a_d:y])$ may replace $A$ for this version of (1). For affine integral readings the unnormalized theorem already counts rows reducing entirely to zero. Appending the constant guide $1$ with local coefficient zero preserves any affine fit and ensures a unit in every integral row. Charge the extra guide in $d$ when using this option.

For ordinary native SVP with $y=f$, compute a rational basis of $E'$ as the kernel of $s^j-1$ for a generator $s$ of $G$. Form the space in (2) from its products with the written guides, and intersect with $P_{\rm native}=(p,\zeta-\omega)$ by integer linear algebra. The prime in this congruence is the native input. The proof works on any qualifying fiber. Skip a zero intersection. In dimension $r'\le\min(n,mdj)$, LLL followed by sphere enumeration to the first reduced vector costs $2^{O(r'^2)}\operatorname{poly}(S)$ for input length $S$. Indeed every Gram–Schmidt length is at least $2^{-(r'-1)/2}$ times that search radius in a size-reduced $3/4$-LLL basis. Every returned word satisfies the original congruence. If a global minimum obeys (1), the best word is globally shortest. For $b\le2C/\beta^{d+1}$ use the same exact search on the original lattice in dimension $n=mb$.

For a filtered target $y=D[f]=\prod_g(gf)^{e_g}$ with nonnegative integer exponents, let $w=\sum_g e_g$. A native energy bound $q(f)\le B$ gives $\|y\|_1\le(\sqrt{nB})^w$ by negacyclic multiplication. Choose $r'$ physical coefficient positions determining every vector in (2). Enumerating their integer values through $\lfloor A\rfloor$ and solving the linear system costs $(2\lfloor A\rfloor+1)^{r'}\operatorname{poly}(S,\log(2A))$ and lists the actual integral target. Each such output is a candidate reading. For example, when $D=1+s$ for a generator $s$ of $G$, the equation $y\,s^2x=(s y)x$ cuts to a $K^{\langle s^2\rangle}$-line containing $f$ at the correct reading. If $y\ne0$, this kernel has rational dimension at most $2m$, since ratios of nonzero solutions are fixed by $s^2$. Intersect it with the original lattice and solve exactly as above. Other filters need a corresponding inversion bound. [Joint filter inversion criterion](TORUS_COLLISION_DESCENT.md)

For fixed $d$, $p\ge 2^{c n}$ with fixed $c>0$, and $m,\beta^{-1},\log(2A)=\operatorname{polylog}(2+S)$, the small-orbit fallback and the large-orbit search both have quasipolynomial cost. Positive filters with polylogarithmic weight and polynomial energy caps satisfy the stated target-size requirement. This gives an exact covered-case solver using a fixed number of input guides, even when the locations and local coefficients of every successful fit are unknown. Existence of such a dense fit for some shortest word on every native input remains open.

## Converse for a given guide space

Let $E\subseteq E'\subseteq K$ have $[E':E]=j$, $[E':\mathbb Q]=m'$ and $[K:E']=b'$. Suppose $y\in\sum_i E'a_i$. Choose $r\ge1$ of the written guides as an $E'$-basis of this span. Write $L\ge1$ for a common bound on their coefficient $\ell_1$ norms. The coordinates of $y$ in this basis reduce at every place above $p$ except possibly the prime divisors of one nonzero integral determinant $\Delta\in O_{E'}$.

For any $E'$ in the theorem, use the $E'$-linear coordinate tests $x\mapsto\operatorname{Tr}_{K/E'}(\zeta^s x)$ for $0\le s<n$. They separate points by nondegeneracy of the relative trace pairing, since the powers of $\zeta$ span $K$ over $E'$. Applied to the $r$ guides, some $r$ rows give an invertible square matrix. Its entries are integral with magnitude at most $b'L$ at every embedding. Its determinant satisfies
$$
                  0<|N_{E'/\mathbb Q}\Delta|\le U^{m'},
                  \qquad U=r!(b'L)^r.                              \tag{4}
$$
If $E'$ contains $i$, it is the unique dyadic cyclotomic subfield of its degree: the group fixing $i$ is cyclic. In that case use the coefficient rows in the integral relative basis $1,\zeta,\ldots,\zeta^{b'-1}$ over $\mathbb Z[\zeta^{b'}]$. Each entry then has magnitude at most $L$, and (4) holds with $U=r!L^r$. The trace proof also covers the cyclic cases outside this cyclotomic subtower.

The same tests applied to the integral $y$ give integral right-hand sides. Cramer's rule makes the basis coefficients integral locally at every $\mathfrak q'\nmid\Delta$. On the complete coset of $\operatorname{Gal}(K/E')$ reading such a place they all reduce to constants. This gives one fit on exactly $b/j$ prescribed sites, with possible further agreements. Since $p$ splits completely, the number of exceptional $E'$-places above $p$ is at most $\log_p |N\Delta|$. In particular $p>U^{m'}$ guarantees one fit on every coset. To obtain density at least $1/j$ on **each** $E$-fiber it suffices that $p^j>U^{m'}$. For **some** $E$-fiber, as in (1), it suffices that $p>U$. Membership in $E'V$ and the determinant can also be tested directly by field linear algebra when $y$ is supplied.

For a nonzero guide space, let $j_*$ be the least relative degree supporting $y$ in (2), and $\beta_*$ the largest fraction fitted by one coefficient tuple on any $E$-fiber. Under the last good-place test for that least field,
$$
 \frac1{j_*}\le\beta_*\le
 \min\!\left(1,\left[\frac Cb+
          2^{d+1}(d+1) j_*^{-1/d}\right]^{1/(d+1)}\right).         \tag{5}
$$
Indeed the random-tuple inequality before (3) holds for every $b$, and the spanning-tuple proof gives $j_*\le(2^{d+1}/\delta)^d$ for every positive maximal density $\delta$. Applying both inequalities on a fiber achieving $\beta_*$ gives the right side. Thus, for fixed $d$ and large enough $b$ that $C/b$ is negligible at inverse-polylogarithmic density, affordable exact subfield degree and inverse-polylogarithmic modular agreement imply one another up to powers. Choosing the guides from the input is the remaining requirement.

## Dense fits in the supplied module and metric

Let $L$ be a projective $O_K$-lattice of fixed rank $r$, with its integral root action and invariant rational metric. Supply $a_1,\ldots,a_d\in L$ and a split prime $p$. On at least $\beta b$ places of one $G$-fiber, suppose a global minimum $f$ satisfies $f=\sum_j c_j a_j$ in the **actual quotient** $L/\mathfrak pL$, with the same $c_j\in\mathbb F_p$ across the agreeing places. An upper bound $U\ge1$ for $\max_j\sqrt{q(a_j)/\mu(L)}$ gives the cost bound below. The algorithm uses the input guides and the supplied density bound.

Take the integral $O_K$-linear coordinates $\chi_1,\ldots,\chi_r:L\to O_K$ constructed by the [projected dual algorithm](DENSE_PROJECTIVE_PRICING.md#short-integral-coordinates-in-the-supplied-metric). Their induced maps take any equality in $L/\mathfrak pL$ to an equality in $O_K/\mathfrak p$; injectivity after reduction is unnecessary. For each $g\in G$, stack the $r$ rows
$$
 (g\chi_i(a_1),\ldots,g\chi_i(a_d),g\chi_i(f)),\qquad 1\le i\le r .
$$
All rows of a correct block lie in the same modular graph. Count a block in a subspace only when **every** row belongs to it. The proof above then gives the same $C,J,j,E'$, using a common bound $A$ for the coefficient norms of these entries. In the vertical-shape estimate choose a nonzero minor of the stacked matrix. Its size is still at most $d+1$. With $d+1$ sampled blocks of nonvertical joint span, at least one entire block is contained in the span of earlier blocks; otherwise the dimension would exceed $d$. In the proof for $W$, each step before spanning $W$ has at least $M/2$ blocks which increase dimension. After the span equals $W$, all $M$ contained blocks may fill the remaining slots. Thus the same lower bound $(M/2)^w$ holds for ordered spanning block tuples. Translate $W$ to contain the entire identity block. The unique interpolation coefficients on the chosen guide coordinates belong to $E'$ and work simultaneously for every row of this block. Injectivity of $(\chi_i)_i$ over $K$ gives $f\in\sum_j E'a_j$ **in $KL$**. Its rational dimension is at most $mdj$. Intersect with $L$ by integer linear algebra and solve the resulting SVP in the original Gram metric.

For a direct bound on the observables, apply the released dual-basis construction to the metric dual with ambient dimension $D=nr$. Every projected dual has normalized covolume at most $\sqrt{D/\mu(L)}$, by Minkowski on its dual sublattice of $L$. The resulting field-independent dual frame satisfies $\sqrt{\mu(L)}\|\phi_i\|\le16D^{3/2}$. Set $A$ to the maximum of $\lceil16nD^{3/2}\rceil$, one, and the directly computed coefficient $\ell_1$ norms of all $\chi_i(a_j)$. This bounds the target entries without knowing the minimum. Each guide entry is bounded by $16nD^{3/2}U$. Thus at fixed $r,d$ the direct lattice search and original-dimension fallback are quasipolynomial for $p\ge2^{cn}$, fixed $c>0$, and polylogarithmic $m,\beta^{-1},\log(2U)$. The frame call has quasipolynomial degree cost and bounded error. The local agreement here is on the actual module elements, so it continues to hold for every valid frame. Amplify the one frame call to the required confidence. [Integral equivariant coordinates and dual frame](PROJECTIVE_RESIDUE_DESCENT.md)
