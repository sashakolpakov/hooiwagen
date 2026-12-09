# Searching nonscalar semilinear pencils by bounded reading prefixes

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), \(R=O_K\), and \(L\) be a projective \(R\)-lattice of fixed ring rank \(r\) with a written positive invariant rational Gram. Fix \(\sigma\) of order \(f\), put \(E=K^\sigma\), \(e=n/f\), and write \(D=nr\), \(m=rf\). Let \(A\) be an integral \(\sigma\)-semilinear map on \(L\), invertible over \(\mathbb Q\). Give integral \(K\)-linear maps \(B_0,B_1,\ldots,B_k\) on \(L\), with \(k\) fixed. All these properties are checked in the source chart. The matrices can have arbitrary written height. The case \(r=1\) permits an entire affine \(E\)-space of multipliers in \(K\) on the linear side of the equation.

For an odd prime \(P\) with \(\sigma P=P\), write \(\mathfrak p=P\cap O_E\). Require that \(A\) be invertible on \(L/PL\). A word \(x\) passes a local condition at precision \(v\) if some unknown tuple \(\lambda_{P,1},\ldots,\lambda_{P,k}\in O_E/\mathfrak p^v\) satisfies
\[
                 Ax=\left(B_0+\sum_{j=1}^k\lambda_{P,j}B_j\right)x
                                  \pmod {P^vL}.                         \tag{1}
\]
Tuples, places and precisions may all differ. Fix \(\gamma>1\), write \(s=s_1(L)\) for the first squared normalized determinant, and take \(s\le B\le2Ds\). Suppose that a nonzero \(x\) of grade at most \(B\) satisfies (1) on a finite product with
\[
                        \left(N\prod_P P^{v_P}\right)^{1/n}
                              >G_0=\gamma\sqrt{B/s}.
\]
An input-only search finds a nonzero source word of grade at most \(q(x)\). At fixed \(r,k,\gamma\) and \(e=O_r(\log(2n))\) its bounded-error expected quantum time is \(2^{O_{r,k,\gamma}(\log^2(2n))}\operatorname{poly}(\beta)\), with \(\beta\) the original written length including the maps. Thus one covered minimum suffices. With coverage of one member of every first orbit, complete shifted lists and root rotation recover the entire first shell. A cap containing the original minimum is available as \(D\) times a rational upper estimate within a factor two of \(s\). [Unknown scalar or recurrence primes](DISCOVERING_UNKNOWN_EIGENVALUE_PRIMES_FROM_SHORT_READINGS.md) · [All-height ideal completion](SMALL_ADDITIVE_RESIDUE_FAMILIES_IN_ANY_MARKED_LATTICE.md)

## Short readings that span at every odd place

By marked approximate SIVP on \(L^\#\) and transference obtain \(D\) independent ordinary dual forms of norm at most \(H=\Phi_D D/\sqrt{s}\), \(\Phi_D=O(D)\). Replace them by a full integral basis \(\ell_1,\ldots,\ell_D\) of \(L^\#\) of norm at most \(H\sqrt{1+(D-1)/4}\). In each prefix saturation choose a primitive quotient lift. Its orthogonal component has length at most \(H\). Round along the preceding basis with Gram–Schmidt coefficients in \([-1/2,1/2]\). This proves the bound and HNF computes the lifts with polynomial written height. [Saturated short basis](SHORT_INTEGRAL_SEMILINEAR_MAPS_FROM_THE_CANONICAL_FLAG.md#full-rank-over-the-field-and-at-a-named-place)

Use the \(E\)-linear readings \(R_i\) characterized by \(\operatorname{Tr}_{E/\mathbb Q}(bR_i(x))=\ell_i(bx)\). The full integer trace-dual basis identifies with a basis of \(\operatorname{Hom}_{O_E}(L,\mathfrak D_E^{-1})\) over \(\mathbb Z\). Consequently the readings span the full \(E\)-dual and their reductions span the dual of \(L/\mathfrak pL\) over \(O_E/\mathfrak p\) at every odd prime. Indeed \(L\) is projective over \(O_E\), and the different is supported over two. Choose an integral basis \(b_1,\ldots,b_e\) of \(O_E\) from signed orbit sums of the power basis: \(\sigma\) is a signed permutation, so each cycle with positive sign product contributes one invariant basis vector. Each element has house at most \(n\). All \(e\) integers \(\ell_i(b_j x)\) have absolute value \(D^{O_r(1)}\) for a through-\(B\) word. Inverting the trace pairing for each tuple yields a set \(S_i\subset\mathfrak D_E^{-1}\) of at most \(H_*=D^{O_r(e)}\) possible readings. Rational outward rounding covers closed bounds. These sets are constructed once. At a known odd place reduce the sets and deduplicate the resulting field values.

## Bounded dimension of the source vectors

Over \(E\), write the ordinary \(E\)-linear \(m\)-by-\(m\) pencil
\[
                   M(T)=A-B_0-\sum_{j=1}^k T_j B_j .
\]
Over an algebraic closure the \(f\) factors of \(K\otimes_E\bar E\) are cycled by the invertible semilinear part. Each \(K\)-linear map preserves the \(r\)-dimensional blocks. At every value of \(T\), a kernel vector is determined by its first block: each subsequent block is obtained using the inverse of an invertible block of \(A\). This gives nullity at most \(r\), including when a diagonal block on the other side is singular. The same proof works over the algebraic closure of the residue field at an eligible place. The relative residue extension is separable and cyclic of degree \(f\), even in positive characteristic.

Use charts with an invertible \((m-a)\)-row, \((m-a)\)-column minor, \(0\le a\le r\) and \(a\le m\). There are \(m^{O(r)}\) charts. If \(a=m\), use the empty determinant one. In a chart the scalar variables are \(T_1,\ldots,T_k\), the \(a\) omitted word coordinates, and an inverse of the minor. Cramer's rule expresses every other word coordinate polynomially in these variables. Impose the inverse equation and the remaining \(a\) rows of \(M(T)x=0\). All degrees are \(O(m+1)\). Only the source vectors \(x\) are counted. A source word may have infinitely many compatible parameter tuples.

For each chart, each linear projection of its constructible source image has closure of dimension at most \(k+r\) and total degree at most \(\Delta=(m+2)^{O_{r,k}(1)}\), with the same bound in every characteristic. The parameter domain has dimension at most \(k+a\) because the inverse of the minor is determined. Its degree is polynomially bounded by affine Bézout in the \(k+a+1\) variables. A polynomial map of degree \(d\) on a degree-\(d_0\), dimension-\(b\) variety has image closure of degree at most \(d_0\max(1,d)^b\). Intersect the image with general linear slices and pull those equations back, slicing any positive-dimensional generic fibers by general source hyperplanes to count the distinct image points. Apply this argument to each irreducible component and to the desired projection of the word coordinates. This proof charges no degree for each additional reading separately.

**Grid bound.** If a closed variety \(X\) has dimension at most \(b\) and sum of component degrees at most \(\Delta\), then \(|X\cap\prod_i S_i|\le\Delta\max(1,H_*)^b\) whenever \(|S_i|\le H_*\). On each positive-dimensional irreducible component choose one nonconstant coordinate. Each of its at most \(H_*\) candidate slices has dimension at most one less and total degree at most the component degree. Induct, with the ordinary degree bound for dimension zero. The grid points in a constructible image are among those of its closure. Thus **at every prefix**, at most \(\Delta H_*^{k+r}\) distinct attainable tuples survive, regardless of reading order.
