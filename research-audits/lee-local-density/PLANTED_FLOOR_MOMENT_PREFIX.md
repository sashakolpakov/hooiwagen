# A prefix of the original moment packet separates competing tags

Alexander Kolpakov

Fix rational \(0<\epsilon<1/4\). For a graph on \(s\) vertices let \(d\) be the least power of two at least \(C_\epsilon(s+2)^4\). Suppose every sufficiently large \(s\) admits a power of two \(n\) and a prime \(p\) satisfying
\[
 d^{K_\epsilon}\le n\le(s+2)^{O_\epsilon(1)},\qquad
 p\equiv\pm1\pmod {2n},\qquad p\le n^{2-\epsilon}.
\]
For suitable constants \(C_\epsilon,K_\epsilon\), Independent Set has a uniform randomized polynomial-time reduction using a constant number of nonadaptive exact squared-minimum decisions on the ordinary coefficient lattices
\[
 \{(x,y)\in R_N^2:y=H x\bmod N R_N\},\qquad
 R_N=\mathbb Z[X]/(X^N+1),\quad H\equiv1\bmod 2R_N .
\]
Here \(N\) is dyadic and polynomial in \(n\). An exact decision oracle gives one-sided error. An all-input bounded-error quantum quasipolynomial solver for these lattices would put NP in bounded-error quantum quasipolynomial time under the displayed prime hypothesis. A quasipolynomial upper window on \(n\) gives quasipolynomial preprocessing and the same complexity-class implication.

The separation uses additional evaluations at the original prime. The resulting modulus in the free two-track basis stays polynomial in \(n\) even though the joint syndrome group has exponentially many elements. The second-prime proof supplies the initial planted-fiber estimate. The list of extra depths and the calibration below allow the ordinary scalar-graph compiler to operate with polynomial numerical coefficients. [Initial competitor count](PLANTED_FLOOR_SECOND_PRIME.md#counting-competitors-at-the-planted-syndrome) · [Scalar-graph compiler](../dyadic-single-row/SCALAR_GRAPH_HARDNESS.md)

## How long a prefix to retain

Use the \(d\) designated Sidon classes modulo \(Q=O(d^2)\mid n\). A plant \(w\) chooses a signed monomial independently and uniformly in each class. Write \(q_0\) for squared coefficient norm, \(e=1\) for a split prime and \(e=2\) for a reciprocal prime. Fix a primitive \(2n\)-th root \(\omega\in\mathbb F_{p^e}\) and let \(S_j\) consist of its first \(j\) odd evaluations. Put
\[
 c=\epsilon/8,\quad a=\lceil cd\rceil,\quad h=d+a,\quad
 k_0=\lceil h/(2e)\rceil,\quad k_1=\lceil d/e\rceil .
\]
At every depth \(j\ge k_0\) use the block parity constraint and \(S_j(x)=S_j(w)S_j(y)\), with coordinatewise multiplication. Through base grade \(q_0(x)+a q_0(y)\le h\), a nonzero zero-tag word is impossible and an odd tag forces a signed monomial. Dividing out the monomial gives a plant in the named fiber at grade \(h\). At \(k_1\) the syndrome separates all plants: their coefficient one-norm is \(d\le ek_1\), their total parity is fixed, and the split or reciprocal Lee decoder is unique at that radius. All these evaluations are part of the same packet. [Lee radii and tag classification](BLOCK_FLOOR_FIRST_MINIMUM.md#all-tags-at-the-base-cutoff)

At the public initial syndrome \(b=S_{k_0}(w)\), let \(F\) be its number of plants and \(B\) its number of base competitors, pairs \((x,y)\) through \(h\) with \(y\ne0\) of even coefficient-sum parity. Under the actual planted law, with probability at least \(0.99-o(1)\),
\[
                         F\ge n^{cd},\qquad B/F\le n^{-cd/4}.          \tag{1}
\]
Indeed if \(F_0=(2n/Q)^d\), then \(\mathbb E[B/F]\le\sum_b B(b)/F_0\le n^{-cd/2}\), while \(F_0/p^{ek_0}\ge n^{2cd}\). The first bound counts at most \((2n+1)^{d-a+O_\epsilon(1)}\) pairs, each compatible with at most \(p^{(c/32)ek_0}\) syndromes. It uses the sparse-tag lemma with fixed tag one-norm bound \(W=\lceil 2+1/c\rceil\). Markov's inequality and the size-biased law \(\Pr(b)=F(b)/F_0\) give (1). [Detailed exponent bounds](PLANTED_FLOOR_SECOND_PRIME.md#counting-competitors-at-the-planted-syndrome)

Take \(\eta=c/64\), set \(T=n^{\eta d}\), and use a public mesh of depths from \(k_0\) to \(k_1\), including both endpoints, with step \(\Delta=\max(1,\lfloor\eta d/(32e)\rfloor)\) and a possibly shorter last step. The number \(G\) of tested depths is \(O(1/\eta)\). Consider a fixed \(b\) satisfying (1). Its uniform plant traces nested fibers on this mesh. Stop in the proof at the first node containing at most \(T\) plants. The last fibers are singletons and the initial node exceeds \(T\), so the stop always exists.

Every mesh step has at most \(p^{e\Delta}\) children. Within any parent with more than \(T\) plants, the chance of falling into a child smaller than \(T/(100G p^{e\Delta})\) is at most \(1/(100G)\). Sum this over the mesh levels, conditioning at each parent. Except with probability \(1/100\), the stopped fiber contains at least \(n^{\eta d/2}\) plants for large \(d\), since \(p\le n^2\) and \(2e\Delta\le\eta d/16\).

Fix any of the \(B\) competing pairs. The tag \(y\) has one-norm at most \(W\). At most \(\tau k_1\) evaluations in the full packet vanish on it, for \(\tau=c/32\) and all sufficiently large parameters. At each other evaluation, \(S_j(x)=S_j(w)S_j(y)\) fixes that coordinate of the plant syndrome. At any given mesh depth this pair is therefore compatible with at most \(p^{\tau e k_1}\) prefixes. This counts even the prefixes for which a future zero of \(y\) will make continuation impossible. Each stopped node has at most \(T\) plants. A union bound over the \(G\) depths and the \(B\) pairs bounds the conditional probability of a contaminated stop by
\[
                (B/F)\,G p^{\tau e k_1} T
          \le G n^{-cd/4+2\tau(d+e)+\eta d}=o(1).
\]
The estimate depends on a fixed \(\epsilon\) in the sparse-tag lemma. The proof uses neither independence of the extra moment coordinates nor distributional estimates for subgroup sums. [Sparse-tag lemma](TWO_SIDED_BLOCK_FLOOR.md#sparse-tags-vanish-at-few-of-the-chosen-checks)

The stop rule, its size and its protection are properties of the prefix values: the node determines all its ancestors. Conditional on a stopped node with both properties, \(w\) is uniform in that node. The reduction tests every mesh depth without computing any fiber size. At each depth the uniform bit-slice and random binary matrix construction produces an invariant quadratic score. At a protected node with at least \(n^{\eta d/2}\) plants a fixed maximum independent set is represented with probability bounded below in terms of \(\epsilon\). One may couple independent scoring coins for all depths after drawing the plant. The stopped node was chosen without any of those coins. On every depth a legal root word below the threshold yields a Boolean support \(U\) satisfying \(|U|-2|E(U)|\ge k\), where \(k\) is the requested independent-set size. Deleting an endpoint of each remaining induced edge gives an independent set of size at least \(k\). [Bit-slice scoring and quantitative success](UNIFORM_PLANTED_BLOCK_FLOOR.md#integer-smoothing-with-a-binary-matrix)

## Calibration and numerical size

At every tested depth use two queries. For calibration put \(\delta=1/(4W)\), decrease the tag price to \(a-\delta\), and use boundary \(h-3\delta/2\). Every competing even tag through the original \(h\) now has grade at most \(h-2\delta\). A word with new grade at most \(h\) has \(q_0(y)\le h/(a-\delta)<W\) for large \(d\). Restoring its original price adds less than \(1/4\); an integral word originally above \(h\) thus has new grade exceeding \(h\). The cheapest odd tags have new grade \(h-\delta\). With no even competitor, all remaining integral nonzero words are at least \(h-\delta\). These two calibration cases have margin \(\delta/2\). Accept a tested depth only if the calibration answer is NO and the ordinary scored answer is YES. The NO case is sound for the whole mesh. On YES, the good stopped node gives constant success, and a constant number of independent repetitions suffices.

For both queries at depth \(j\), let \(I=\ker D_Q\cap\ker S_j\). The shear can use the known plant itself as the lift of both right-hand sides. Enlarge the two tracks to \(I\oplus I^{-1}\) in sheared coordinates. For \(y\in I^{-1}\setminus R_n\) the denominator-energy bound gives \(q_0(y)\ge n/(4\log_2[R_n:I])\). Arrange
\[
                 n>\frac{4(h+1)}{a-\delta}\log_2[R_n:I]
\]
on every tested depth, using \(\log_2[R_n:I]\le Q+e k_1\log_2p\) and increasing \(K_\epsilon\). The fractional tags then have base and calibration grades above \(h+1\). The explicit basis and its inverse use a constant number of field shears with polynomial numerical bounds: the odd factors, at all depths and in both residue-degree cases, use a single idempotent modulo \(p\). [Free two-track basis and denominator bound](FREE_CANONICAL_BLOCK_FLOOR.md)

For scoring use the established determinant-one perturbation and scalar rounding with its inverse-polynomial root-score margin. For calibration the diagonal track-price change needs only a rational approximation to \(\sqrt{a-\delta}\) and determinant-one normalization by the resulting scalar; the score shears may be omitted. A polynomial numerical denominator suffices to make the induced relative squared-norm error below \(\delta/(16(h+1))\) after normalization. This preserves the calibration gap, including the fractional-tag guard. The ordinary scalar-graph construction has a constant number of elementary factors at dyadic precision \(O_\epsilon(\log n)\), can force the two rows to agree modulo \(2\), and gives a polynomial numerical power-of-two modulus. Orthogonal degree padding makes the new degree equal to that modulus without changing the first minimum. All cutoffs can be transferred with rational slack between the bounds before integer rounding. [Score realization and dyadic padding](../dyadic-single-row/SCALAR_GRAPH_HARDNESS.md#matching-the-modulus-to-the-degree)

Scanning degrees and primary candidate primes costs polynomial time in the largest degree examined, also with a fixed rational exponent slack. The number of depth queries, repetitions and oracle amplifications depends only on the fixed \(\epsilon\). The condition on a subquadratic primary prime is still needed for (1). Beyond that condition, randomizing the mesh depth alone supplies no larger guaranteed initial fiber.
