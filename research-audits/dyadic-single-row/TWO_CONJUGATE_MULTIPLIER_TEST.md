# Two conjugates on a fixed trace slice

Let $n\ge8$ be a power of two, $K=\mathbb Q(\zeta_{2n})$, $F=K^+$ and $d=[F:\mathbb Q]=n/2$. For a fractional $O_K$-ideal $I$ and $0\ne x\in I$, put $A=(x)I^{-1}$ and $D=N_K A$. The Hermitian squared length of $x$ has positive real conjugates $h_i$. The determinant scale is $g=\operatorname{GM}(h)/D^{1/d}$. For $y\in I$, define $u(y)=(y/x)\overline{(y/x)}$. Its physical cost is $d^{-1}\sum_i h_i\sigma_i(u(y))$. These conventions agree with the [one-variable test](PHYSICAL_MULTIPLIER_MINIMUM_TEST.md).

Fix a nonidentity $\tau\in\operatorname{Gal}(F/\mathbb Q)$ of order $s$. Put $E=F^\tau$ and $m=[E:\mathbb Q]=d/s$. Index the embeddings of $F$ cyclically, writing $i+e$ for $\sigma_i\tau$. Suppose a nonzero polynomial $P\in F[U,V]$ of total degree $k\ge1$ and a rational $M>0$ satisfy
$$
 N_F P(u(y),\tau u(y))\in M\mathbb Z\qquad(y\in I).
$$

**Theorem.** For every $B>0$ there is an integer $k/2\le r\le k$ for which
$$
 \sup_{v_i>0,\ \sum h_i v_i=dB}
 \left|\prod_i P^{\sigma_i}(v_i,v_{i+e})\right|
 \ \ge\ M\left[\frac{B}{2g}\exp\left(-C\left\{
 \frac1s+\frac{s}{n}\big(1+\log^2(2sk)\big)\right\}\right)\right]^{rd}.
$$
Here $C$ is absolute. A uniform strict bound below $M$ on this slice can therefore force vanishing only up to $B/g\le2+o(1)$ whenever $s\to\infty$ and $s(1+\log^2(2sk))=o(n)$. In particular one can take dyadic $s\asymp\sqrt n$ and any $k\le\exp((\log n)^{C_0})$ for fixed $C_0$. Such automorphisms exist in the cyclic real Galois group. The supremum uses an exact trace. The divisor hypothesis ranges over the entire ideal.

## The real embeddings

Pair the embeddings $i,i+d/2$, unless $e=d/2$, in which case use $(0,1),(2,3),\ldots$. In both cases $i$ and $i+e$ belong to different pairs. Give each pair an independent angle uniform on the circle and set its two $h_i v_i/B$ coordinates equal to $1+\cos\theta,1-\cos\theta$. This has exactly the required trace and is strictly positive almost surely. For each tested pair, $v_i,v_{i+e}$ are independent.

Choose a monomial of total degree $k$. One of its exponents is at least $k/2$. Order the variables with that variable first and take the lexicographically leading monomial $cU^a V^b$ of $P$, with the exponents here written in the original variable order. Then $r=a+b\ge k/2$. For an arcsine coordinate $v=B(1+\cos\theta)/h$, Jensen's formula on the quadratic in $e^{i\theta}$ gives $\mathbb E\log|v-z|\ge\log(B/(2h))$ for every complex $z$. Apply this first conditionally in the chosen variable, leaving its leading coefficient as a univariate polynomial in the other variable, then apply it again. The leading coefficient vanishes on a set of measure zero. The positive part of the logarithm is bounded on the compact box, and these successive lower bounds also give integrability. Sum the expectations over embeddings. Since $i\mapsto i+e$ is a permutation, the supremum is at least
$$
 |N_F c|\left(\frac{B}{2\operatorname{GM}(h)}\right)^{rd}.
$$

## Divisibility on ideal words

Fix a rational prime $p$. Choose a generator $y_0$ for the semilocal fractional ideal $A^{-1}\otimes\mathbb Z_p$, and let $\eta=N_{K/F}(y_0)$ in $F\otimes\mathbb Q_p$. Put $\theta=\zeta+\zeta^{-1}$ and $\delta=\tau\theta-\theta\ne0$. Test the local words $y_0(S+\theta T)$ with $S,T\in O_E\otimes\mathbb Z_p$. Their relative norm polynomial is
$$
 Q(S,T)=N_{F/E}\!\left(P\big(\eta(S+\theta T)^2,(\tau\eta)(S+\tau\theta T)^2\big)\right),
 \qquad \deg Q\le N:=2sk.
$$
The norm multiplies the $s$ conjugate polynomials, fixing the indeterminates. For each $E$-prime $v\mid p$, let $b_v$ be the least valuation of $Q$ on $O_{E,v}^2$. The linear forms are independent in each field component since $\delta\ne0$. The component polynomials and their product are nonzero, so $b_v$ is finite. Finite valuations are locally constant near points attaining these minima. Approximate the resulting local words simultaneously by one element of $A^{-1}=I/x$, by the Chinese remainder theorem. It follows that $\sum_{v\mid p}f_v b_v\ge v_p(M)$, where $f_v$ is the absolute residue degree. This permits dependencies between the $F$-prime evaluations above $v$.

Write $m_v(Q)$ for the least valuation of its coefficients, $q_v=Nv$, and $L_v(N)=\sum_{j\ge1}\lfloor N/q_v^j\rfloor$. Tensor-product Lagrange interpolation on two sets of $N+1$ integral nodes gives $b_v\le m_v(Q)+2L_v(N)$. Choose nodes by using the base-$q_v$ digits of their indices as successive residue digits. At depth $j$ each index shares its residue with at most $\lfloor N/q_v^j\rfloor$ others. Thus every Lagrange denominator has valuation at most $L_v(N)$, and every numerator polynomial has integral coefficients. This is the local fixed-divisor interpolation used in [Bhargava's work on polynomial functions](https://collaborate.princeton.edu/en/publications/p-orderings-and-polynomial-functions-on-arbitrary-subsets-of-dede/).

For each $F$-prime $w\mid v$, let $m_w$ be the least coefficient valuation of the polynomial inside the norm. The inverse two-by-two linear substitution has entries in $\delta^{-1} O_{F,w}$. In homogeneous degree $2r$, its inverse costs at most $2r v_w(\delta)$. The recovered coefficient of $U^{2a}V^{2b}$ is $c\eta^a(\tau\eta)^b$, so
$$
 m_w\le v_w(c\eta^a(\tau\eta)^b)+2r v_w(\delta).
$$
Gauss content is multiplicative, by reducing normalized factors modulo the maximal ideal. Extension valuations rescale by the ramification index, so $m_v(Q)=\sum_{w\mid v} f(w/v)m_w$, also at ramified primes. The valuation ideal of $\eta$ at $p$ is that of $(N_{K/F}A)^{-1}$. Its conjugate contributes the same absolute ideal norm. Multiplying the bounds over $p$ yields
$$
 |N_F c|\ge M D^r |N_F\delta|^{-2r}\prod_v (Nv)^{-2L_v(N)}.
$$

## The price as the order varies

Lift $\tau$ by $\zeta\mapsto\zeta^j$ with $j\equiv1\pmod4$. Its order in that group of lifts is $s$, so $\gcd(j-1,2n)=2n/s$ and $\gcd(j+1,2n)=2$. Factoring $\delta$ as a root of unity times $(1-\zeta^{j-1})(1-\zeta^{j+1})$ gives $|N_F\delta|=2^{n/s+1}$. The real field $E$ is the standard real subfield of $\mathbb Q(\zeta_{4m})$, including $E=\mathbb Q$ when $m=1$. Its odd prime norms are $1$ or $-1\pmod{4m}$, with at most $m$ primes for each numerical norm. Use $L_v(N)\le N/(q_v-1)$ and $L_v(N)=0$ for $q_v>N$. Each term with $q_v=4mj\pm1$ costs at most $O(N\log(2N)/(mj))$ per prime. The harmonic sum over $j$ and the $O(N)$ loss for the unique dyadic prime give
$$
 \sum_v 2L_v(N)\log q_v=O\!\left(N[1+\log^2(2N)]\right).
$$
Divide by $rd\ge kd/2$ and combine with the archimedean estimate.

The explicit loss factor in the finite inequality costs polynomial time in $n,N$ and the written input length to compute. Sieve rational primes through $N$, compute each odd residue degree as the least $f\ge1$ with $p^f\equiv\pm1\bmod 4m$, and include $m/f$ primes of norm $p^f\le N$. The product has polynomial bit length by the displayed estimate. This prices the bound for quasipolynomial $k$. Fixed orders and full-order conjugations lie outside the vanishing-loss conclusion. At the half-turn, for example, every integral $u\in O_F$ satisfies $u-\tau u\in2O_F$. Additional global conditions on profiles, or tests operating on separate parts of the slice, require their own analysis.
