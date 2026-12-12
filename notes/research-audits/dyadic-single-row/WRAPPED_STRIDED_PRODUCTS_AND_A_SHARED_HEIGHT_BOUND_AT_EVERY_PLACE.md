# A shared height bound for products of cyclic shifts with wraparound

Use a packed integral reading \(z\in O_K\) of an original shortest word, with all ordinary power coefficients bounded by \(Q=D^{O(1)}\), where \(D\) is the original dimension. This can be the [single unary score](ONE_HEIGHT_BUDGET_FOR_MANY_LOWER_FIELD_FACTORS_OF_AN_ORIGINAL_WORD.md) or a [verified square ordinary score frame](OPTIMIZING_ON_ALL_TWO_DIMENSIONAL_FLATTENINGS_OF_AN_ORIGINAL_WORD.md), padded and packed into a dyadic field of degree \(n\in[D,2D)\). Only an injective rational word map is needed. Write \(K=\mathbb Q(\zeta_{2n})\), \(F\) for a standard subfield of degree \(f\), \(N=n/f\), and \(\eta=\zeta^N\). We allow \(F=\mathbb Q\), when \(\eta=-1\). Assume the following representation at a first in an actual acquired chart:
\[
        z=b\zeta^h\prod_j P_j(\zeta^{e_j}),\qquad
        b\in F^\times,\quad 0<e_j<N,\quad P_j\in F[Y],\quad
        1\le d_j=\deg P_j.
\]
Monomial shifts can be included in \(h\); changing a stride by \(N\) only changes its coefficients by roots in \(F\). No coefficient or factor is provided. Set \(d=\sum_j d_j\), \(g_j=\gcd(N,e_j)\). For any fixed \(0<\delta<1\), suppose
\[
                 \sum_j d_j g_j\le(1-\delta)N.
\]
The factors may have different strides and their product may wrap around and collide many times in the actual relative basis. For \(h_j\) the ordinary projective height of the coefficient tuple of \(P_j\),
\[
                \prod_j h_j\le 2^d\exp(d/\delta)\, nQ.             \tag{1}
\]
In particular if \(d=O(\log(2D))\), \(f\max_j d_j=O(\log(2D))\), these products admit a strict quasipolynomial search for the original shortest word. Include the empty product separately. For binomials of independent odd strides the left side of the stride condition is their count. This permits arbitrary relative positions and signed cyclic cancellations.

## Finite places

First form the product with unit rotation and without \(b\), and write its relative coefficient vector \(p\) on \(1,\zeta,\ldots,\zeta^{N-1}\). At each finite place of \(F\) locally normalize each polynomial by a coefficient of maximal absolute value. We claim the normalized product has at least one unit coefficient on that relative basis. At odd places \(X^N-\eta\) has \(N\) distinct geometric roots modulo the prime. Among their \(e_j\)-th powers there are \(N/g_j\) distinct points, each with multiplicity \(g_j\). A nonzero reduced polynomial kills at most \(d_jg_j\) of the original roots, and their union misses at least one. Therefore the reduced product in the quotient algebra is nonzero.

At the unique dyadic place normalize \(v_K(1-\zeta)=1\). The uniformizer of \(F\) has upper valuation \(N\), including \(2\) when \(F=\mathbb Q\). The element \(w_j=\zeta^{e_j}-1\) has valuation \(g_j\). Write the normalized polynomial after the integral unitriangular change \(Y=1+W\); at least one resulting coefficient is a unit. The valuations of its nonzero terms at \(W=w_j\) are distinct modulo \(N\) because \(d_j g_j<N\). Thus no leading term cancels and the value has upper valuation at most \(d_j g_j\). The product has upper valuation strictly below \(N\). If all of its relative coefficients lay in the lower maximal ideal it would have valuation at least \(N\). Multiplication by the rotation \(\zeta^h\) permutes the relative coefficients with lower roots of unity as multipliers. Undoing all normalizations gives equality between the local coefficient sup norm of the product and the product of all local coefficient sup norms. This includes fractional coefficients and nonprincipal coefficient ideals.

## Archimedean places

Fix a lower complex embedding. The \(N\) possible images of \(\zeta\) are equally spaced on the unit circle. Factor each \(P_j(Y)\) over \(\mathbb C\) into linear factors and a leading scalar. Its largest coefficient modulus is at most \(2^{d_j}\) times the product of the coefficient sup norms of these linear factors, including the leading scalar once. This follows immediately by expanding the product.

For each linear factor, divide its modulus on the circle by the larger of its two coefficient moduli. The resulting modulus is \(|1-r e^{i\theta}|\) with \(0\le r\le1\) and a possibly translated or reversed angular variable. The stride gives \(q=N/g_j\) equally spaced phases each repeated \(g_j\) times. Remove a closest phase to zero, including its full repeated fiber. Among the \(q\) phases the \(k\)-th smallest absolute angular distance is at least \(\pi(k-1)/q\). Indeed an arc covering \(k\) of the points has length at least \(2\pi(k-1)/q\). The triangle inequality gives \(|1-r e^{i\theta}|\ge |1-e^{i\theta}|/2\ge |\theta|/\pi\) on \([-\pi,\pi]\). Therefore the sum of the negative parts of the logarithms over the retained phases, with multiplicities, is at most \(g_j\sum_{l=1}^{q-1}\log(q/l)\le N\), using natural logarithms and the integral of \(-\log x\) on the unit interval.

The union of the removals from all \(d\) linear factors deletes at most \(\sum_j d_jg_j\) sites. On the common set of at least \(\delta N\) sites the sum of all their negative logarithmic parts is at most \(dN\). One site incurs total loss at most \(d/\delta\). Hence the product of original coefficient sup norms is at most \(2^d e^{d/\delta}\) times the largest modulus of the evaluated product. Restore the scalar \(b\), use the product formula over \(F\), and apply the finite-place equality just proved. The actual relative coefficients of \(z\) are integral, and every upper embedding of \(z\) is bounded by its ordinary power-basis one-norm \(nQ\). This gives (1).

## Original search

Guess the rotation, the list of strides and the positive degree composition of \(d\). This takes \(n^{O(d+1)}\) choices. Bound \(\sum_j\lceil\log_2 h_j\rceil=O_\delta(d+\log(nQ))\) by (1), and enumerate all such integer allocations. After normalizing one nonzero coefficient per factor, each scalar ratio belongs to the appropriate [small-field height catalogue](A_CLASSICAL_HEIGHT_CATALOGUE_IN_A_SMALL_DYADIC_FIELD.md); missing coefficients can be zero. Even all false tuples have total cost at most
\[
 2^{O_\delta(f\max_j d_j\,(d+\log(nQ)))}\operatorname{poly}(D,\beta)
\]
for each support/degree list, including the Cartesian product. Compute the actual product in the cyclotomic field, discard zero, and pull its \(F\)-line back to the original lattice by rational linear algebra and saturation. Exact ordinary SVP in the resulting rank at most \(f\) section returns a feasible word for every nonzero section; compare in the original Gram. Projective normalization only changes the unknown scalar \(b\). This is an exact first-bearing search under the stated representation and budget conditions. No guarantee that some shortest word on an arbitrary marked input admits such factors follows from coefficient boundedness alone.
