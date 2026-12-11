# Shortest words outside a common family of rational templates

In the coefficient cube \(R^2\), where \(R=\mathbb Z[X]/(X^n+1)\) and \(n\) is dyadic, a single split-place equation gives lattices with the same ambient coordinates and different slopes. For almost every slope, every shortest word stays at Euclidean distance greater than \(\sqrt n\) from a prescribed family of rationally parametrized sets. The family can depend arbitrarily on the split prime and place. The parameter values, the choice among its maps, and the parameter domains used in the search can depend on the slope.

Precisely, put \(K=2^{16}\). For all sufficiently large dyadic \(n\) choose a prime \(p\in[K^n,2K^n]\) as below and **any** \(a\in\mathbb F_p\) of order \(2n\). For \(t\in\mathbb F_p\) let
\[
 L_t=\{(x,y)\in R^2:y(a)=t x(a)\},\qquad q(x,y)=q_0(x)+q_0(y),
\]
where \(q_0\) is squared coefficient length. In the common real coefficient coordinates fix a bank of \(\exp(o(n))\) maps \(V:\mathbb R^\ell\dashrightarrow\mathbb R^{2n}\). Each coordinate is a real rational function, with numerator and denominator of total degree at most \(D\), on the domain where its denominator is nonzero. The coordinates may have distinct denominators. Suppose \(\ell\log(D+2)=o(n)\) uniformly across the bank. Constant maps are allowed. Then, for all but an \(\exp(-\Omega(n))\) fraction of slopes, every nonzero word of \(L_t\) through squared cap \(4Kn\) is at distance greater than \(\sqrt n\) from the union of the images. The cap contains every first. Adding the zero map also ensures that these lattices have normalized squared minimum at least \(n/(2K)\).

The quantifiers fix a bank and then bound its set of exceptional slopes. A new template extracted from each full \(L_t\) can use different coefficient functions for different slopes. Such a collection is covered only when the resulting maps fit a common bank as above. Coefficient heights, computation time, and the rule selecting a real parameter value play no role in this geometric bound.

## One short word determines at most one slope

Take all interval primes congruent to \(1\bmod 2n\). By Siegel–Walfisz their number is \(\gg K^n/n^2\), since \(2n=O(\log(K^n))\). For \(0\ne z\in R\), Parseval in the coefficient basis and arithmetic-geometric mean give \(1\le |N(z)|\le q_0(z)^{n/2}\). A word of grade at most \(4Kn\) has at most \(O(\log n)\) prime divisors of its norm in this interval. Its integer coefficient vector has \(\ell_1\)-norm at most \(2\sqrt K n\); signs and weak compositions bound the number of these vectors by
\[
 2^n\binom{n+\lfloor2\sqrt K\,n\rfloor}{n}
 \ \le\ [2e(1+2\sqrt K)]^n.
\]
The bracket is less than \(K\). Discard every interval prime dividing one of these nonzero norms. The fraction discarded among the split primes is exponentially small. Every retained prime works simultaneously at all its degree-one places: \(z(a)=0\) would imply \(p\mid N(z)\). [Siegel–Walfisz, Theorem 12.1](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=129) · [Earlier split-prime norm exclusion](../../LIVE_SPLIT_PRIME_TRELLIS.md) · [A single split place on a fixed physical cap](AN_EXACT_GRAPH_AT_ONE_SPLIT_PLACE_ON_THE_ORIGINAL_CAP.md)

For such a prime, a nonzero pair through \(4Kn\) in any \(L_t\) has \(x(a)\ne0\). Otherwise \(x=0\) and the equation forces \(y(a)=0\) and \(y=0\). The pair therefore determines \(t=y(a)/x(a)\). The lattice is stable under simultaneous scalar rotation, and has ordinary index \(p\) in \(R^2\) by surjectivity of \((x,y)\mapsto y(a)-tx(a)\). Its squared determinant scale is \(p^{1/n}\). Minkowski's cube bound in dimension \(2n\) gives \(\mu(L_t)\le2n p^{1/n}\le4Kn\). These calculations take place in the same physical coordinates for every slope.

## Covering rational images at the physical scale

Fix \(C>0\) and \(0<e_0<1\), independently of \(n\). The portion of one such image in the closed ball of radius \(C\sqrt n\) has a Euclidean \(e_0\sqrt n\)-net of size at most
\[
 \exp\!\left(O_{C,e_0}\!\left(\ell\log\frac{(D+2)n}{\ell}\right)\right)
 \qquad (1\le\ell\le n).
 \tag{1}
\]
The centers may lie outside the image. A constant map needs at most one center. In particular (1) is \(\exp(o(n))\) under the stated parameter bound, since \(\ell\log(n/\ell)=o(n)\) when \(\ell=o(n)\). For a fixed concern with rounding at half-integers a count on the entire coordinate grid would instead yield a factor of order \(\log n\) per parameter even at bounded degree. The coarser covering argument below uses coordinate thresholds at the scale of the tube. [Earlier half-integer tests for exact sparse quotients](DENSE_FIRST_WALL_FRACTIONS.md)

Record the indices \(H\) of the \(\ell\) largest absolute coordinates of an image point, breaking ties by index. There are at most \(\binom{2n}{\ell}\) choices. On \(H\) cover the ball of radius \(C\sqrt n\) in \(\ell\) real dimensions by balls of radius \(e_0\sqrt n/2\), using at most \((1+4C/e_0)^\ell\) centers by disjoint-ball packing. Every remaining coordinate has absolute value at most \(T=C\sqrt{n/\ell}\).

Fix \(H\) and take any finite separated set of \(M\ge2\) vectors on its complementary coordinates, with mutual distances at least \(e_0\sqrt n/2\), from image points having this \(H\). Choose one parameter witness for each. Draw a complementary coordinate \(i\) uniformly and a real threshold \(u\) uniformly in \([-T,T]\). For any two of the vectors \(v,w\), the probability that the signs of \(v_i-u\) and \(w_i-u\) differ is
\[
 \frac{\sum_{i\notin H}|v_i-w_i|}{2T(2n-\ell)}
 \ \ge\ \frac{\sum_{i\notin H}|v_i-w_i|^2}{4T^2(2n-\ell)}
 \ \ge\ \frac{e_0^2\,\ell}{32C^2 n}.
\]
Ties have probability zero for the finitely many witnesses. Hence for some \(m=O_{C,e_0}((n/\ell)\log(2M))\) probes, every pair has distinct strict sign strings, by the union bound over pairs. At a parameter witness, the sign of a probe for coordinate \(P_i/Q_i\) is the sign of the polynomial \((P_i-uQ_i)Q_i\), of degree at most \(2D\). Only one denominator is used in each test. When \(m<\ell\), distinct strings give \(\log M\le\ell\log2\). Otherwise Warren's strict-sign theorem bounds \(M\) by \((4e\max(1,2D)m/\ell)^\ell\). Writing \(v=\log(2M)/\ell\), this implies \(e^v\le C'_{C,e_0}(D+2)(n/\ell)v\), and thus \(v=O_{C,e_0}(\log((D+2)n/\ell))\) using \(v\le e^{v/2}\) for \(v\ge0\). A maximal such separated set covers the complementary coordinates at radius \(e_0\sqrt n/2\); the bound on every finite separated set also bounds a greedy maximal set. Combining the two nets and all choices of \(H\) proves (1). [Warren's strict-sign bound, Proposition 5.4](https://web.math.princeton.edu/~nalon/PDFS/tools1.pdf#page=17)

## From nets to distances of actual words

Clip each image to radius \(C\sqrt n\) with \(C=2\sqrt K+2\), and take \(e_0=1/4\). If the distance of a cap word to the union of the images is at most \(\sqrt n\), there is an image point within \((1+1/32)\sqrt n\), including when the infimum is unattained. This point is inside the clipping ball. Replace its net center by a nearest integer vector, rounding coordinatewise by any fixed convention. The displacement introduced by rounding is at most \(\sqrt{n/2}\) in \(2n\) coordinates. The cap word differs from the resulting integer center by an integer correction of length at most
\[
 (1+1/32+1/4+1/\sqrt2)\sqrt n<2\sqrt n .
\]
Such a correction has \(\ell_1\)-norm at most \(2\sqrt2\,n\), so the number per center is at most \([2e(1+\sqrt2)]^{2n}\) by signs and weak compositions. All maps together have \(\exp(o(n))\) centers. Each compatible nonzero cap word determines at most one slope. Dividing the resulting count by \(p\ge K^n\) proves the theorem, since \([2e(1+\sqrt2)]^2<K\). Including the zero map yields \(\mu(L_t)>n\) and the claimed normalized lower bound. This proof counts possible words without constructing nets or testing which primes were retained.

In particular every common affine subspace of dimension \(\ell\) is represented by a degree-one map. In any prescribed dictionary of at most \(An\) real vectors for fixed \(A\), even the union of all supports of size at most \(c_A n\) misses the same tubes for almost every slope, for some \(c_A>0\). For \(s=\lfloor c_A n\rfloor\), count the spans using at most \(\sum_{j\le s}\binom{\lceil An\rceil}{j}\) supports and use (1) on each. The logarithm of the combined net size divided by \(n\) tends to zero as \(c_A\downarrow0\), uniformly for large \(n\). Choose \(c_A\) small enough to retain the strict exponential margin in the correction count. Coefficients in those spans can be arbitrary reals. This gives a linear lower bound on the number of dictionary vectors needed even for the indicated approximation to a shortest word, with the dictionary fixed before the slope.
