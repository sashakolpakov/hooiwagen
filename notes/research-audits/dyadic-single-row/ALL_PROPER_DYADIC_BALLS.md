# The last modulus bit with near-fourfold balls at every proper level

Alexander Kolpakov

Let $R=\mathbb Z[X]/(X^n+1)$ for dyadic $n\ge2$. In the systematic coefficient graph $\Gamma_H(M)=\{(x,e)\in R^s\times R^s:e\equiv Hx\pmod {MR^s}\}$, write $m_M$ for the squared Euclidean minimum. Fix rational $0<\varepsilon\le1$.

**Theorem.** Consider an oracle that decides $m_Q<4m_{Q/2}$ for dyadic $Q$ given $H$ and the complete closed coefficient ball through $(4-\varepsilon)m_M$ at every proper divisor $M$ of $Q$, including the minima. Arbitrary exact fixed-rank dyadic marked SVP reduces to this decision by deterministic polynomial-bit Turing reduction. Each query has graph rank $2(r+1)$ for original rank $r$ and polynomial total list size. The theorem also holds when the oracle accepts only the following blockwise compiler outputs: the actual rounded membership matrix of an odd-index coefficient source with an even scalar offset on that block, in direct sum with a single scalar membership block with its own offset. The result uses the freedom to choose the offsets separately. The earlier reduction supplies the immediate predecessor's shortest shell. [Last-bit compiler reduction](../../LAST_BIT_COMPILER_SVP.md) · [Strict last-bit decision](../../LAST_BIT_DOUBLING_DECISION.md)

## Separating an integer-grade test

It suffices to decide $\mu(I)\le V$ for an odd-index coefficient submodule $I\subset R^r$ and a binary integer $V\ge1$. The coefficient and odd-index reductions preserve the original minimum by known rounding. Write $D=[R^r:I]$ and $C=rn$. The compiler supplies a rational field matrix $P$ with $x\in I$ iff $Px\in R^r$. Every nonzero element of each fractional row ideal $R+\sum_j P_{ij}R$ has coefficient length at least $D^{-1/n}$. [Membership rows and norm estimate](../../DYADIC_GRAPH_LIFT.md) · [Odd-index reduction](../../LAST_BIT_COMPILER_SVP.md#giving-the-coefficient-source-odd-index)

Maintain an **integer** lower bound $1\le W\le\mu(I)$, initially 1. While $W\le V$, set
$$
 U=\min(V,W+\lfloor\varepsilon W/32\rfloor),
 \qquad \delta=\min(1/4,\varepsilon W/64).
$$
Choose a dyadic integer $T>2(U+2)$ and the even integer $a$ nearest to $a_*=(2T^2/(U+\delta)-1)^{1/2}$. Double $T$ until $a\ge128(C+1)(U+2)/\delta$. Comparisons with the odd integer midpoints are exact by squaring. With $K=1+a^2$, $\Delta=2aC+C^2$, these choices yield
$$
 \left|2T^2/K-(U+\delta)\right|\le\delta/4,
 \qquad (\Delta/K)(U+2)<\delta/8. \tag{1}
$$
Indeed $|a-a_*|\le1$, $|(1+a_*^2)/K-1|\le3/a$ and $\Delta/K\le3C/a$.

Choose a dyadic $M_0>4T+2D(1+a+C)T$ and set $Q=M_0T$. Round the coefficients of $QP$ to integers of specified parities so the rounded block reduces to $I_r$ modulo 2. For its rounding error $E$ the coefficient operator norm is at most $C$. Set $H_0=QP+E+aI_r$. For every $M_0\mid M\mid Q$, the entire source-block ball through $2T^2$ consists of the intended lifts
$$
 (x,(aI_r+E)x),\quad x\in I,\qquad
 b(x)=\|x\|^2+\|(aI_r+E)x\|^2\le 2T^2.
$$
Indeed for $e=H_0x-Mz$ the residual $(Q/M)Px-z=(e-(aI_r+E)x)/M$ lies componentwise in the row ideals and has length strictly below $D^{-1/n}$. Hence it vanishes. Multiplication by $Q/M$ is injective on the odd-order cokernel of $I$, so $x\in I$. Conversely every stated lift satisfies the graph equation. Also $|b(x)-K\|x\|^2|\le\Delta\|x\|^2$.

## All proper levels and the top decision

Take $H=\operatorname{diag}(H_0,1+M_0)$. The scalar block comes from the membership row $1/T$ of $TR$ with zero offset and the upward odd tie choice at $Q/T=M_0$. Off-block zeros remain zero. The two block energies add.

For $2\le M\le M_0$, the scalar block is the identity modulo $M$ and supplies a word of grade 2. A graph word of grade 1 is impossible because $H$ is the identity modulo 2. Thus $m_M=2$; also $m_1=1$. At each such level enumerate all ordinary integral vectors of grade at most 7 and test exact graph membership and the required cutoff. There are polynomially many trials, since at most seven coordinate positions can be nonzero.

For $M=M_0k$ with $k\mid T$, every scalar-block word through $2T^2$ satisfies $e=x$: the difference belongs to $M_0R$ and has length at most $2T<M_0$. The graph equation then says $x\in kR$. Conversely all pairs $(kz,kz)$ occur. The scalar minimum is exactly $2k^2$. For every proper $k\le T/2$, the desired cap computed using this scalar minimum is at most $(1-\varepsilon/4)2T^2$. The full source block has no nonzero through that cap, because
$$
 (K-\Delta)W>(1-\varepsilon/4)2T^2 .
$$
In fact $(1-\Delta/K)W\ge W-\delta/8\ge W(1-\varepsilon/512)$, while $(1-\varepsilon/4)2T^2/K\le W(1-\varepsilon/4)(1+13\varepsilon/256)$ by (1). Hence $m_M=2k^2$ and the **whole closed ball**, including possible ties, consists precisely of the scalar pairs $(kz,kz)$ with $\|z\|^2\le4-\varepsilon$. Listing these requires only coefficient grades 0 through 3.

At $Q/2$ the minimum is $T^2/2$, so the comparison threshold is exactly $2T^2$. If $\mu(I)\le U$, (1) places a nonzero intended source lift strictly below this threshold. If $\mu(I)>U$, integrality gives $\mu(I)\ge U+1$. By (1), $(K-\Delta)(U+1)>2T^2$. The separated source block contributes no nonzero word through the threshold and the scalar block attains it. Thus a strict drop answers the original decision YES. Otherwise update $W=U+1$ and return NO if $W>V$.

There are $O(1+\varepsilon^{-1}\log(V+2))$ trials, each with $O(\log Q)$ supplied levels. The first power meeting each displayed lower bound has polynomial bit length, including the choices when $V$ and $D$ are numerically large. All failed trials, listed vectors and rational comparisons are covered by the polynomial for fixed $\varepsilon,r$. Binary search with a written feasible upper bound recovers the minimum. Composing marked search-to-value gives a physical witness when required. [Marked search and value](../../INVARIANT_SEARCH_TO_VALUE.md)

At factor 4 even the **open** predecessor ball suffices. Write $P=\Gamma_H(Q/2)$, $F=\Gamma_H(Q)$, and $b=m_{Q/2}$. The inclusions $2P\subseteq F\subseteq P$ let us test each nonzero supplied word of grade strictly below $4b$ for fine membership. If all fail, double any supplied shortest word of $P$ to attain the exact fine minimum $4b$. The scan charges the actual list size.

For a nontrivial even predecessor modulus all grades are even because \(e=x\bmod2\). If \(\varepsilon b\le2\), the supplied closed list already contains every grade strictly below \(4b\). The reduction for fixed \(\varepsilon\) uses unrestricted binary heights, so the absolute width \(\varepsilon b\) can grow.

## Using the supplied words to test the omitted shell

The supplied list through $(4-\varepsilon)b$ permits one exact test beyond its radius. Form pair sums from the list of coarse words through $3b$. Keep nonzero sums in $F$ of grade strictly below $4b$. Only words in the same next-bit carry class need be paired, since $(Hx-e)/(Q/2)$ reduced coefficientwise modulo two is an additive map on $P$ with kernel $F$. Direct comparison costs at most quadratic time in the supplied list size, up to polynomial bit factors.

This test recovers **every** improving word $w$ that fails to define a Voronoi facet of $P$. Indeed $w\notin 2P$ since $0<q(w)<4b$. By the parity characterization of relevant vectors there is a $w'\equiv w\bmod 2P$, $w'\ne\pm w$, with $q(w')\le q(w)$. The coarse words $u=(w+w')/2$ and $v=(w-w')/2$ are nonzero, each costs at least $b$, and
$$
             q(u)+q(v)=(q(w)+q(w'))/2<4b .
$$
Hence both cost strictly less than $3b$ and their sum is $w$. In the reduction above, at $Q/2$ all these supplied words have zero source block. Their sums cannot give a strict fine improvement using the scalar block alone. Consequently **every** improving word on those queries defines a coarse facet and has zero next-bit carry. The residual task includes selecting one such facet from its lattice presentation. Prior work treats the parity characterization and the cost of enumerating or sampling facets adjacent to a known one. [Midpoint facet search](../../MIDPOINT_FACET_SEARCH.md) · [Last-bit facet adjacency](../original-target-2026-12-05/continuation/LAST_BIT_FACET_STAR.md)

The same pair test with the closed \(3b\)-ball recovers nonfacet words through the closed \(4b\) boundary as well, after explicitly adding the doubles of coarse minima. For \(w\notin2P\) the preceding proof changes only the two strict inequalities into weak ones. For \(0\ne w\in2P\) through \(4b\), \(w/2\) must already be a coarse minimum. Recovering one minimizing word at equality requires only one double.
