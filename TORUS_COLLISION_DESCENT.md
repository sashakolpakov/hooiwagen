# A conductor cut from repeated residue values

A few distinct values among many split residues force an exact stabilizer of a bounded-height field element. The values, their locations within the set of usable sites, and the stabilizer need not be supplied. Several different stabilized multiplicative readings of the same shortest word can determine one low-dimensional physical search.

## Counting equal residues, including poles

Let $K=\mathbb Q(\zeta_{2n})$ with $n\ge 8$ dyadic, $s(\zeta)=\zeta^5$, and $N=n/2$. The group $\langle s\rangle$ has order $N$ and fixes $\mathbb Q(i)$. Let $p=1\pmod{2n}$ be prime. Embed a cyclic subgroup $U\le\langle s\rangle$ of order $b$ into the set of split places by acting on a fixed place above $p$. They are $b$ distinct places. Let $H$ be the multiplicative absolute projective height using coordinate maxima. Write $H(z)=H([1:z])$.

For distinct $x,y\in K$, the number of places above $p$ where their reductions agree in $\mathbb P^1(\mathbb F_p)$ is at most
$$
 \frac{n\log(2H(x)H(y))}{\log p}.                                      \tag{1}
$$
At each finite place divide each homogeneous coordinate pair locally by its common valuation. At an agreement the resulting two-by-two determinant vanishes in the residue field, including when both reductions are poles. In the product formula for the nonzero determinant these places contribute at least $\log p$ apiece beyond the two common valuations. At all finite places the determinant is bounded by the product of the two coordinate maxima and at infinity by twice this product. Multiplying the inequalities proves (1), independently of homogeneous representatives.

Suppose a field element $z$ of height at most $H_0$ has at most $k$ distinct reduced values on some $M\ge b/2$ sites in this orbit. The subset and its values may be unknown. Write $C=n\log(2H_0^2)/\log p$ and $h=|\operatorname{Stab}_U(z)|$. Count ordered pairs of good sites with equal values, including the diagonal. Cauchy–Schwarz gives at least $M^2/k$. Each of the $h$ stabilizing shifts contributes at most $M$. Every other shift compares $z$ with a distinct conjugate of the same height and contributes at most $C$ by (1). Consequently
$$
 M^2/k\le hM+(b-h)C.                                                       \tag{2}
$$
If $b\ge 8kC$, then $bC\le M^2/(2k)$, hence $b/h\le 2bk/M\le4k$. This is an *exact* stabilizer in characteristic zero. The relative index is dyadic. On a proper subgroup orbit the corresponding index in $\langle s\rangle$ gains a factor $N/b$, which must be charged. In what follows each measurement uses a full $b=N$ orbit; different measurements can use different orbits or different subsets. For $N<8kC$, direct exact SVP in degree $n=2N$ costs $2^{O(N^2)}\operatorname{poly}(S)$ for input bit length $S$. Thus the small-orbit fallback is quasipolynomial when $kC$ is polylogarithmic.

## Combining readings without locating their values

For $D=\sum_j d_jX^j\in\mathbb Z[X]/(X^N-1)$ put $D[f]=\prod_j(s^jf)^{d_j}$ for $f\ne0$. Give filters $D_i$, nonzero written guides $a_i\in K$, and alphabet bounds $k_i\ge1$. Suppose that for one true minimum $f$, each
$$
                         z_i=D_i[f]/a_i
$$
has at most $k_i$ distinct reductions on at least half of some full split orbit. This is a joint hypothesis on one word. A finite multiplicative chart with at most $k_i$ distinct compatible normalized characters on those sites implies it. Equality (2) also applies when the alphabet arises in another way. In the native model $P=(p,\zeta-\omega)$, $q(f)=\operatorname{Tr}(f\bar f)/n\le B$, a usable bound is $H(z_i)\le H(a_i)(1+B)^{\|D_i\|_1/2}$. Indeed $H(f)\le\sqrt{1+B}$ by integrality and AM–GM, and absolute height is submultiplicative. A known height bound for a fractional $f$ can be used in its place.

In the large-orbit case (2) bounds every stabilizer index by $4k_i$. Write $v$ for the largest order of any root of $X^N-1$ common to all $D_i$, using $v=1$ if there are none. Compute $v$ by dyadic cyclotomic divisibility. Choose $t\mid N$ as the largest of $v$ and the largest dyadic integers at most $\min(N,4k_i)$ for the individual filters. Then $s^tz_i=z_i$ for every $i$. Put
$$
 Q_t=(X^N-1)/(X^t-1),\qquad y=s^t f/f,\qquad h_i=s^t(a_i)/a_i .
$$
We have $Q_t[y]=1$ by telescoping and $D_i[y]=h_i$. The polynomials $D_i,Q_t$ have no common complex root. Solve by rational linear algebra and clear denominators to obtain
$$
                      \sum_i A_iD_i+UQ_t=L\pmod{X^N-1},\qquad L\in\mathbb Z_{>0}.
$$
Degree-$<N$ representatives suffice in the cyclic polynomial algebra. Its rational dimension is $N$; Cramer's rule on an independent set of columns gives polynomial bit lengths even when $L$ is numerically large. Consequently
$$
                             y^L=\prod_i A_i[h_i].                          \tag{3}
$$
All bases on the right are written field elements or their conjugates. Retain their exponents in binary.

Recover the line without expanding (3). The following compact reconstruction was communicated in the repository's Socratic discussion. Write $q_0$ for squared coefficient norm. Let $w$ be an integral target with $q_0(w)\le B_0$ and $y=s^tw/w$; in the native case take $w=f$, $B_0=B$.

1. Form an integer $J\ge1$ divisible by $L$ and by the rational denominators and nonzero integral numerator norms of all the explicit bases in (3). Its bit length is polynomial in the written input. Choose an auxiliary prime $q=1\pmod{2n}$ with $q\nmid J$. If $v$ bounds the number of prime divisors of $J$ by its bit length, take a power of two $m>v$ with $m\le2(v+1)$. Each of the $m$ classes $1+2ni\pmod{2nm}$, $0\le i<m$, is reduced. The least-prime-in-a-progression bound gives a prime of size $(2nm)^{O(1)}$ in each, and at least one avoids $J$. Scanning split primes and testing divisibility therefore has polynomial cost. [Xylouris, *On Linnik's constant*](https://arxiv.org/abs/0906.2749)
2. Set $R_0^2=2^{2n}B_0$ and choose $k$ with $q^k>(2B_0R_0^2)^{n/2}$. Fix a primitive $2n$-th root modulo $q$ and lift it to $q^k$ by Hensel's lemma. At this place evaluate the right side of (3) by signed binary powering of units. Try every nonzero residue modulo $q$ whose $L$-th power has that value modulo $q$. Each root lifts uniquely to a root $u$ modulo $q^k$ since $q\nmid L$. There are at most $q-1$ trials, independent of the numerical size of $L$.
3. For each lifted $u$ use integer LLL on the full-rank lattice of pairs $(a,b)\in O_K^2$ with $a+ub=0$ at the lifted place modulo $q^k$. A congruence on the power-basis coefficients gives its integer basis by HNF. On the true branch this lattice contains $(-s^tw,w)$, of squared norm at most $2B_0$. Three-quarter LLL in dimension $2n$ gives a nonzero pair with $q_0(a)+q_0(b)\le R_0^2$; discard longer outputs on other branches. The integral element $c=aw+b\,s^tw$ then vanishes modulo the chosen $q^k$ on the true branch, since $y$ is a local unit and $(a+by)w=c$. Cauchy–Schwarz at each embedding followed by AM–GM gives $|Nc|\le[(q_0(a)+q_0(b))\,2B_0]^{n/2}<q^k$. Thus $c=0$.
4. Solve $ax+b\,s^t x=0$ over $\mathbb Q$. Every nonzero kernel is a line over $E_t=\operatorname{Fix}(s^t)$: both coefficients must be nonzero, and the ratio of two solutions is fixed by $s^t$. On the true branch this is $fE_t$. For each candidate take the exact intersection with the original lattice and use LLL and sphere enumeration in its inherited metric. The dimension is at most $2t$. This costs $2^{O(t^2)}\operatorname{poly}(S')$, including the polynomially many unsuccessful branches, where $S'$ includes the written filters, guides and cap. All finite precisions have polynomial bit length. Every returned word is verified in the original lattice.

For a fractional target coordinate of height $H_*$, the absolute norm $d_0$ of its denominator ideal is a rational integer at most $H_*^n$ clearing that denominator. Every conjugate of the coordinate has absolute value at most $H_*^n$. Therefore some integral representative with the *same* quotient $y$ has coefficient energy at most $H_*^{4n}$. Use any integer ceiling on that cap, with bit length $O(1+n\log(2H_*))$, in compact reconstruction; finding $d_0$ is unnecessary.

For $p\ge2^{c n}$ with fixed $c>0$, polylogarithmic $k_i$, $v$, and $\log H(z_i)$ bounds suffice for quasipolynomial total work, counting both the small-$N$ fallback and the large-$N$ selector. Integer upper bounds for the collision constants may be used throughout. A paid finite menu of filter/guide tuples can be exhausted; coverage is required for one tuple on one minimum. The algorithm can run the induced candidate searches without checking the unknown collision hypothesis. It has no certification of optimality from a missed chart alone.

## One matched guide gives a single physical leaf

Suppose $a_i=D_i[g]$ for the same known nonzero $g$. Take $x=f/g$. Equation (3) applied to $x$ says that $u=s^tx/x$ is a root of unity. Also $Q_t[u]=1$. All roots of unity of $K$ are powers of $\zeta$. Write $u=\zeta^j$, $c=5^t$, and $d=N/t$. The last identity gives $2n\mid j(1+c+\cdots+c^{d-1})$. The sum has 2-adic valuation $\log_2d$: when $d$ is doubled, the extra factor is $1+c^d=2\pmod4$. Thus $4t\mid j$. On the other hand $v_2(5^t-1)=2+\log_2 t$ by successive doubling, so every such torsion element is $s^t(\zeta^h)/\zeta^h$ for some integer $h$, including the trivial case $t=N$. Hence $f\in\zeta^h gE_t$. Signed scalar rotation is an original lattice isometry. The one physical leaf $P\cap gE_t$ therefore contains a rotated minimum. Neither the torsion exponent nor the alphabets are needed. The same assertion holds for an invariant rank-one fractional ideal with its original metric.

### A fractional exponent test for $2+\zeta$

Let $c=2+\zeta$, take a written nonzero guide $a$, and fix signed $e$ and positive $l$. Suppose the reading $z=(f/a)^l/c^e$ is constant on at least $\beta N$ regular sites of a full split orbit. The constant is unknown and may be any nonzero residue. Use (2) with $k=1$ and $C=n\log(2H(z)^2)/\log p$. If $N\ge 2C/\beta^2$, its stabilizer index is at most $2/\beta$. Let $t$ be the largest dyadic integer at most $\min(N,2/\beta)$. Require $t<N$. Then $\tau=s^t$ is nontrivial and $\tau z=z$, so
$$
 \left(\frac{\tau(f/a)}{f/a}\right)^l=\left(\frac{\tau c}{c}\right)^e.
$$
Distinct conjugates of $c$ generate coprime ideals. A common prime would divide their difference, a root of unity times $1-\xi$ for a nontrivial dyadic root of unity $\xi$, whose norm is a power of two. But $|Nc|=2^n+1$ is odd. The positive prime-ideal valuations of $c$ have gcd one. Otherwise $2^n+1$ would be a perfect power. It lies strictly between $(2^{n/2})^2$ and $(2^{n/2}+1)^2$, and if it were an odd power $b^q$ with $q>1$ odd, the odd factor $1+b+\cdots+b^{q-1}>1$ of $b^q-1$ would divide $2^n$. At every prime of $c$, the displayed equality therefore gives $l\mid e\,v(c)$, hence $l\mid e$.

If $l$ divides $e$, $u=(f/a)/c^{e/l}$ has $u^l$ fixed by $\tau$. Thus $\tau u/u$ is torsion, and the preceding coboundary argument puts a rotated minimum on the single leaf $P\cap a c^{e/l}E_t$. For example, on a projectively scaled orbit $f(\rho)=\lambda a(\rho)(2+\rho)^s$, any candidate $ls=e\pmod{p-1}$ supplies the required constant on the covered sites. The test also allows an arbitrary pointwise factor whose $l$-th power is constant. It handles torsion offsets whose discrete-log representatives are large without enumerating those representatives. The height condition is essential: $H(z)\le(H(f)H(a))^l3^{|e|}$, so binary encoding of huge $e,l$ alone gives no affordable lift. Enumerating proposed pairs and constructing $a c^{e/l}$ when applicable must also be charged. For fixed positive $\beta$ and $|e|,l,\log H(a),\log H(f)$ polylogarithmic, the cost is quasipolynomial on $p\ge2^{cn}$ for fixed $c>0$, including exact SVP when the large-$N$ test fails.

## Unknown polynomial phases on a dense set of sites

Number one full orbit by ordinary integers $0\le j<N$, using the reductions of $s^jz$ at the initial place. Allow a reading $z=D[f]/a$ to have the following form on at least $\alpha N$ sites:
$$
 z_j= v_j\prod_\nu u_\nu^{P_\nu(j)},\qquad
 u_\nu\in\mathbb F_p^\times,\quad |\{v_j\}|\le k,\quad v_j\in\mathbb F_p^\times .
$$
The bases, polynomials, labels and usable sites are unknown. Each $P_\nu$ is integer-valued of degree at most $d$ on the integer indices; integrally lifted polynomials in the exponent group also suffice. The proof uses ordinary differences on nonwrapping intervals, so it does not require the phase to be periodic at the end of the orbit. Only the maximum degree matters, even when the number of phase factors is large. The density assumption counts finite nonzero true values. If a given density counts zeros and poles, (1) with $0$ and $\infty$ bounds their total number by $2n\log(2H_0)/\log p$ for a nonzero finite $z$ of height at most $H_0$. Subtract that bound before using the density.

Set $\alpha_0=\alpha$, $\alpha_{l+1}=\alpha_l^2/8$ and $H_l=\lceil8/\alpha_l\rceil$. Assume initially $N\ge H_l$ for $0\le l<d$. A subset of $M\ge\alpha_lN$ indices has at least $\alpha_l^2N/8$ pairs of the form $(j,j+h)$ at some stride $1\le h<H_l$. Indeed partition the interval into $J\le2N/H_l$ successive blocks of length at most $H_l$. The number of unordered same-block pairs is at least $M^2/(2J)-M/2\ge M^2H_l/(8N)$. There are fewer than $H_l$ possible positive differences. All these pairs stay within the original index interval.

At this stride replace $z_j$ by $z_{j+h}/z_j$. The labels now range over at most $k^2$ distinct nonzero ratios, and every phase polynomial loses one degree. Iterate on the surviving indices. The resulting cube uses only finite, nonzero reductions of the original reading. Some tuple of $d$ strides in the written menus produces
$$
 G[z],\qquad G(X)=\prod_{l<d}(X^{h_l}-1),
$$
with at most $k'=k^{2^d}$ distinct nonzero values on at least $\alpha_d N$ sites, as the residual phase is constant. Its height is at most $H_0^{2^d}$. Put $C'=n\log(2H_0^{2^{d+1}})/\log p$. If $N\ge 2k'C'/\alpha_d^2$, inequality (2), with the actual number of surviving sites, gives stabilizer index at most $2k'/\alpha_d$.

Perform this operation separately for every reading, using its own density, degree, alphabet and strides. In the preceding optimizer substitute $G_iD_i$ and $G_i[a_i]$ for its filter and guide. Every new common cyclotomic order either was common to the original filters or divides a selected stride; hence it is at most $\max(v,\max_{i,l}H_{i,l})$. Choose $t$ large enough among divisors of $N$ by taking the largest dyadic order through that bound or through any stabilizer bound $2k_i^{2^{d_i}}/\alpha_{i,d_i}$, clamped to $N$. Try at most $\prod_i\prod_{l<d_i}(H_{i,l}-1)$ simultaneous stride tuples, including unsuccessful choices. Each $G_i$ has at most $2^{d_i}$ signed terms counted with multiplicity, so construction and compact powering are charged to their written expansions. With matched guides $a_i=D_i[g]$, the one physical leaf $P\cap gE_t$ works across all tuples: the common upper bound for $t$ can be computed before knowing any stride. If a lower bound on $N$ in this argument fails, direct SVP costs $2^{O(N^2)}\operatorname{poly}(S)$ as above. For bounded degrees and densities bounded away from zero, polylogarithmic $k_i$, $v$ and height logarithms on $p\ge 2^{cn}$ give quasipolynomial cost when the full tuple menu is also quasipolynomial. One may choose at most $1+\log_2 N$ of a larger collection by retaining a filter excluding each cyclotomic factor of order above $v$, provided its chosen reading has the same word coverage. The individual stride menus are then constant in $N$ when degrees and densities have uniform fixed bounds.

## Fixed module rank

For an invariant Hermitian lattice of module rank $r$, prepare a $K$-basis $b_1,\ldots,b_r$ by the released bounded-error adapted-basis procedure. The coordinates of every minimum $f=\sum_j x_j b_j$ satisfy $H([1:x_1:\cdots:x_r])\le(\sqrt2\,16nr)^r$. This handles arbitrary coefficient height and nonfree integral modules. For each coordinate branch on zero or use filters and written guides as above for $x_j$. The agreement conditions concern the actual chosen split prime and actual adapted coordinates; allow for the completeness error of the basis call. Increase $t$ to the largest required coordinate index. All lines can be enlarged to $E_t$-lines by taking the $E_t$-span of a generator. For every tuple of candidate lines take their direct sum in the written basis, intersect it with the original lattice, and optimize exactly in the original metric. Its rational dimension is at most $2rt$ and the leaf cost is $2^{O(r^2t^2)}\operatorname{poly}(S')$. At fixed $r$ the product of the polynomial candidate lists remains polynomial. With matched guides in separate coordinates the torsion rotations may differ. Trying their relative exponents costs at most $(2n)^{r-1}$ once a common scalar rotation is removed. Quasipolynomial coverage at this one step gives a complete optimizer because the child is priced directly. An unconditional low-alphabet guide, or a comparably priced alternative on the missed native minima, remains open. [Adapted-coordinate height, field arithmetic and subroutine cost](FIXED_RANK_REFLECTION_CUTS.md)
