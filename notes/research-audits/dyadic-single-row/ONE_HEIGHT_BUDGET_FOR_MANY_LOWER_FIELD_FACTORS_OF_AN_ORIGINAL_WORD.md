# One height budget for many lower-field factors of an original word

Let \(L\) be a positive rational unary marked lattice of dyadic degree \(n\). Acquire one nonzero integral score \(Z:L\to O_K\) from the written original Gram and mark, where \(K=\mathbb Q(\zeta)\) and \(\zeta\) has order \(2n\). Its extension is a \(K\)-linear isomorphism. The signed rotations of its seed row ensure that every power coefficient of \(Z(x)\) has absolute value at most the known \(Q=n^{O(1)}\) for every original first \(x\). One certified construction obtains a primal incumbent \(U\) and nonzero dual row \(l\) with \(\|l\|_*^2U\le n^2\Phi_n^4\), and uses \(Z(x)=\sum_{j<n}l(J^{-j}x)\zeta^j\), \(Q=\lceil n\Phi_n^2\rceil\), with the released polynomial factor. This is a single root chart for the entire construction. [Acquisition, signs and certification](SHORT_RATIONAL_RELATIONS_BETWEEN_THE_TWO_HALVES_OF_AN_ACQUIRED_FIRST_WORD_SCORE.md#acquiring-the-score-at-every-actual-node)

Fix constants \(k\ge2\) and \(c>0\). Try every standard dyadic CM subfield \(E=\mathbb Q(\zeta^N)\subseteq K\) of degree \(m=n/N\le c\log_2(2n)\), \(m\ge2\). The rational field may also be tried. For a tried field, suppose a first \(x\) has
\[
       Z(x)=b\,\zeta^h\prod_{j=1}^{t}F_j(\zeta^v),
       \qquad F_j(X)=\sum_{e\in S_j}c_{je}X^e,
\]
with \(0\ne b,c_{je}\in E\), \(0\le t\le c\log_2(2n)\), \(2\le |S_j|\le k\), \(S_j\subseteq\{0,\ldots,N-1\}\), and an odd common stride \(v\). All coefficients, supports, the field, the stride and the rotation are unknown. A monomial factor can be absorbed into the rotation and scalar. Either of the following conditions suffices for exact recovery of an original minimum in bounded-error quantum \(2^{O_{c,k}(\log^2(2n))}\operatorname{poly}(\beta)\) bit work. Multiple overlapping factors, nonunit coefficients and nonprincipal coefficient ideals are allowed.

* All sums \(\sum_{j} e_j\), with \(e_j\in S_j\), are distinct modulo \(N\). In this case the term count itself implies \(t\le\log_2 N\). This includes arbitrary disjoint binary digit blocks, even when a common stride or rotation changes their written order.
* The sum of the ordinary spans \(\sum_j(\max S_j-\min S_j)\) is less than \(N\). There is no restriction on collisions or signs within this exponent interval. All cancellations in its ordinary convolution are permitted.

The theorem refers to a first in the actually acquired chart. A success statement for a randomized chart supplier requires this property on its returned chart with the claimed probability, or a promise that some first has the property for every chart it can return. Alternately try a polynomial-size bank and require one returned chart to qualify. The optimizer checks all proposed terminal words in the original metric.

## Global arithmetic budget

Write \(Z(x)=\sum_{i<N}z_i\zeta^i\) over \(E\). All \(z_i\) are integral. With both complex embeddings counted and the normalized trace, Parseval gives \(\operatorname{av}_{\sigma:E\hookrightarrow\mathbb C}\sum_i|\sigma z_i|^2\le nQ^2\). For a tuple \(z\), use the projective height \(H_2(z)\) with Euclidean norm at each infinite place and maximum norm at every finite place; normalize by absolute degree. It is invariant under multiplication of the whole tuple by one nonzero field element. Integrality and the geometric-to-quadratic mean bound therefore give
\[
                         H([z_i])\le H_2(z)\le \sqrt n\,Q.             \tag{1}
\]
The usual absolute multiplicative height \(H\) uses the maximum at infinity too. Under any odd stride or monomial rotation, rewriting in the relative power basis permutes positions and multiplies each coefficient by a lower root of unity. This preserves both heights.

Put \(h_j=H([c_{je}]_{e\in S_j})\ge1\). In the distinct-sums case the nonzero coordinates of \(z\) consist exactly of the complete tensor of products of one coefficient per factor, multiplied by a common scalar and individual lower roots of unity. Its local maximum equals the product of the local factor maxima, up to the size of the common scalar. Using the product formula gives
\[
                             \prod_{j=1}^t h_j=H([z_i]).               \tag{2}
\]

For the ordinary interval, divide out the lowest monomial of each factor and put \(F=\prod_j F_j\) with these shifts understood. The resulting degree is less than \(N\), so its ordinary coefficient vector agrees with the true relative power coordinates up to the same permutation, units and common scalar. Put \(A_k=\binom{k-1}{\lfloor(k-1)/2\rfloor}\). For any nonzero complex polynomial with at most \(k\) nonzero terms, each coefficient has modulus at most \(A_k\) times its Mahler measure, independently of the exponents. [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/pdf/1810.12413#page=2)

At every infinite place apply this bound to each factor. Mahler measure is multiplicative and \(M(\sigma F)\le\|\mathrm{coeff}(\sigma F)\|_2\) by Jensen and Parseval on the unit circle. At each finite place the coefficient maximum norm is exactly multiplicative: rescale each factor by a coefficient of maximum absolute value and reduce; the product of the nonzero reduced polynomials is nonzero. Consequently
\[
                   \prod_{j=1}^t h_j
                       \le A_k^t H_2(z)\le A_k^t\sqrt n\,Q.            \tag{3}
\]
Binomials have \(A_2=1\). Equations (2) and (3) apply to projective coefficient tuples and do not require generators of their content ideals. A small represented value alone need not bound the heights of its written cyclic factors. For example in the relative quadratic subfield generated by \(w=\zeta^{N/2}\) for even \(N\), one may write \(1+w=(T+w)((1+w)/(T+w))\) for arbitrarily large rational integers \(T\). Both factors have two terms over \(E\) for \(T>1\), and the first factor's projective height is \(T\). The two-term bases multiply with wrap modulo \(N\).

## Searching and testing the original fibers

For an integer \(a\ge0\), a catalogue containing every point of \(\mathbb P^{s-1}(E)\) of height at most \(2^a\), \(2\le s\le k\), is available in \(2^{O_k(m(1+a)+\log^2(2m))}\operatorname{poly}(\beta,a+1)\) work. Indeed the saturated line of \([y_i]\) in the ordinary power cube \(O_E^s\) has squared determinant scale \(H_2(y)^2\le s\,2^{2a}\). This follows locally from the inverse of the ideal generated by the \(y_i\) and the Euclidean norm at infinity. The cube has every canonical slope one. Apply the [ramified residue line-list algorithm](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md#enumerating-the-projective-residues-at-the-required-precision) with bound \(s2^{2a}\). It enumerates at most \(2^{O_k(m(1+a))}\) candidate residue directions; its canonical steps have fixed native rank. Keep the entire returned list as a superset, using any nonzero field representative from its saturated basis. Fixed rational-field height lists use primitive integer coordinates directly.

Enumerate the fields, \(h,v\bmod 2n\), all support sets, and \(t\) in the stated ranges. The support choices cost \(2^{O_{c,k}(\log^2(2n))}\). Either support condition is directly testable; in the first test there are at most \(k^t=n^{O_{c,k}(1)}\) sums even on a failed trial. One can instead test all proposed words without using either filter. Guess nonnegative integers \(a_j\) of total at most \(\lceil\log_2(A_k^t n Q)\rceil+t\). By (1)–(3), \(a_j=\lceil\log_2 h_j\rceil\) is covered as a single allocation. There are \(2^{O_{c,k}(\log(2n))}\) allocations. For each, enumerate the Cartesian product of the respective coefficient catalogues. Its cardinality and the sum of work bounds, including incorrect factors, are at most
\[
   2^{O_k(m(t+\sum_j a_j)+t\log^2(2m))}\operatorname{poly}(\beta,n)
                      =2^{O_{c,k}(\log^2(2n))}\operatorname{poly}(\beta).
\]
One can cache each catalogue by field, tuple size and budget. Its integral bases and one normalized coordinate vector per point have polynomial bit height in \(m,a,\beta\) by the bounded index and the metric of the cube. The product of at most \(O(\log n)\) factors still has polynomial coefficient bits by ordinary integral power-basis multiplication after clearing one denominator per factor. The expected zero-error catalogue routine may be truncated and amplified at the indicated total call count. The certified root score has the same priced acquisition guarantee as its predecessor.

For each candidate product \(w\ne0\) compute the actual saturated lattice \(L\cap Z^{-1}(Ew)\) by rational equations and integer HNF in the original basis. The common unreported scalar \(b\) is free in this single field line; no guessed scalar needs to be integral. Solve ordinary exact SVP on this rank-\(m\) lattice in \(2^{O(m)}\operatorname{poly}(\beta,n)\) bit work and lift a shortest vector. Compare all verified original grades. The true product supplies a section containing an original first, and all terminal words belong to \(L\), proving equality under the stated promise. The terminal uses the original metric with no factorized energy or matching assumption at any intermediate cut. [Micciancio and Voulgaris, Theorem 1.1](https://doi.org/10.1137/100811970)
