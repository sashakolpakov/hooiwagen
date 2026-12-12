# Dense quotients at the first change of minimum

Alexander Kolpakov

Let \(n\) be a power of two and \(R=\mathbb Z[X]/(X^n+1)\). Write \(q_0(w)\) for the sum of squares of the \(n\) coefficients of \(w\). A root means a signed power of \(X\). For \(0\ne w\in\mathbb Q\otimes R\), let \(s(w)\) be the minimum of \(\max(|\operatorname{supp}f|,|\operatorname{supp}g|)\) over \(f/g=w\). Supports refer to the power basis, and coefficients of \(f,g\) may be arbitrary rationals. Both inversion and multiplication by a root preserve \(s(w)\).

**Theorem.** For all sufficiently large dyadic \(n\) there is a rational positive definite \(X\)-invariant form \(q_1\) on the free unary module \(R\) with the following properties. The roots have cost 1 throughout \(q_t=(1-t)q_0+tq_1\). At the first parameter \(t_*\) where another word ties them, every new shortest word \(w\) satisfies
\[
                         s(w)>c\,n/(\log n)^2
\]
for an absolute \(c>0\). Each such word strictly improves on the roots immediately after \(t_*\). The ordinary lattice at the wall is indecomposable. Both \(q_1\) and the wall form have rational Gram matrices with \(O(\log n)\) bits per entry. The random construction below produces a suitable segment with probability \(1-\exp(-\Omega(n/\log n))\).

This tests the strategy of searching from the entire known initial shell by quotients with polylogarithmic supports. It concerns ratios between an old minimum and an entering minimum. Other operations applied directly to the Gram matrix could compute the entering word.

## Counting integral sparse quotients in a bounded box

Put \(U=\lceil2n^2\rceil\). There are at most \(n^{O(s)}\) integral \(w\) in the power-basis box \([-U,U]^n\) with \(s(w)\le s\). Fix two supports, with at most \(n^{2s}\) choices, allowing zero coefficients on them. Let \(D(g)\) be the determinant of multiplication by \(g\), and \(C_j(f,g)\) the \(j\)th coordinate of its adjugate applied to \(f\). Both polynomials have degree at most \(n\) in \(2s\) variables. For every rational \(g\ne0\), \(D(g)>0\) since the field norm is a product of complex conjugate pairs. The strict signs of
\[
 C_j(f,g)-(k+\tfrac12)D(g),\qquad
 0\le j<n,\quad -U-1\le k\le U ,
\]
uniquely specify every integral represented \(w\) in the box. No equality occurs at its representation. Warren's strict-sign bound for \(M=O(nU)\) tests of degree \(n\) in \(2s\) variables gives at most \((4\mathrm e nM/(2s))^{2s}\) sign patterns when \(M\ge2s\). This proves the count, regardless of the heights of the representing coefficients. [Warren, Theorem 3](https://doi.org/10.1090/S0002-9947-1968-0226281-1) · [Exact sparse-quotient enumeration](SPARSE_INCUMBENT_FRACTIONS.md)

## A uniform lower-tail estimate

Let \(d=n/2\), and choose one embedding \(\sigma_i\) from each complex conjugate pair. Put \(x_i=|\sigma_i w|^2\), whose average is \(q_0(w)\). For a nonzero integral nonroot \(w\), \(h=w\bar w\) differs from 1, since otherwise \(q_0(w)=1\). The nonzero algebraic integer \(h(h-1)\) in the real subfield gives \(\prod_{i=1}^d x_i|x_i-1|\ge1\).

For \(z\ge0\), \(z|z-1|\exp(-2(z-1))\le9/10\). Its two interior extrema are at \(1\pm1/\sqrt2\), and the larger value is less than \(0.86\). For \(q_0(w)\le2n^4\), put \(H=2dn^4\) and \(K=2+\log H\), so that \(x_i\le H\). The same upper bound holds with \(\min(x_i,K)\) in the exponential. Above \(K\) the expression is at most \(H^2\exp(-2(K-1))=\exp(-2)\). Multiplication and logarithms give
\[
     d^{-1}\sum_i\min(x_i,K)\ge1+\delta,\qquad
                         \delta=\tfrac12\log(10/9).
\]
Clipping preserves an absolute gap while bounding each summand by \(O(\log n)\). [Auxiliary-polynomial inequality for a supplied multiplier](PHYSICAL_MULTIPLIER_MINIMUM_TEST.md)

Choose a uniformly random \(d/2\)-subset \(T\) of places. For each fixed nonroot through this cap,
\[
 \Pr\left[\frac2d\sum_{i\in T}x_i\le1+\frac{\delta}{2}\right]
                         \le \exp(-\Omega(n/\log n)).
\]
First take independent fair indicators \(\xi_i\). The sum of the independent variables \(\xi_i\min(x_i,K)/K\) has mean at least \(d(1+\delta)/(2K)\). The displayed event forces a fixed relative lower deviation, of size at least \(\delta/(2(1+\delta))\) times the mean. The multiplicative Chernoff bound for independent variables in \([0,1]\) gives \(\exp(-c_0d/K)\). Conditioning on exactly \(d/2\) ones costs a factor \(O(\sqrt d)\). A union bound with the preceding count shows that, except with probability \(\exp(-\Omega(n/\log n))\), every such nonroot of sparsity at most \(c n/(\log n)^2\) has hot average greater than \(1+\delta/2\). Take \(c\) sufficiently small.

## The segment and its first wall

Put \(\epsilon=n^{-4}\). Start from the real invariant endpoint
\[
  \widetilde q_1(w)=\frac{2}{d(1+\epsilon)}
      \left(\sum_{i\in T}x_i+\epsilon\sum_{i\notin T}x_i\right).
\]
Every power-basis unit has cost 1. In the real orthogonal Fourier decomposition the eigenvalues are \(2/(1+\epsilon)\) and \(2\epsilon/(1+\epsilon)\), each with multiplicity \(n/2\). Thus the squared determinant scale is \(2\sqrt\epsilon/(1+\epsilon)\). For all sparse nonroots in the preceding cap the endpoint cost exceeds \((1+\delta/2)/(1+\epsilon)\).

Obtain a rational \(q_1\) by keeping the diagonal 1 and rounding the independent off-diagonal coefficients of this symmetric negacyclic matrix to multiples of \(n^{-10}\). Copy each rounded coefficient to its signed translates and transpose, respecting the forced zero at lag \(n/2\). If the coefficient at lag 1 vanishes, set it to \(n^{-10}\) and propagate the same symmetry. One may approximate the Fourier sums within \(n^{-10}/10\) before rounding. The symmetric error has operator norm at most \(3n^{-9}\) by its absolute row sums. This approximation and uniform sampling of a balanced subset take polynomial bit time (expected polynomial time for exact random sampling). The Fourier sums need \(O(\log n)\) bits of absolute precision beyond their \(O(\log n)\) accumulation loss.

Consequently \(q_1\succeq\epsilon q_0\) for large \(n\). Each sparse nonroot of \(q_0(w)\le2n^4\) retains a strict endpoint margin over 1, since the change in its cost is at most \(6n^{-5}\). At least \(n/2\) eigenvalues of the rational Gram are at most \(3\epsilon\), and all are at most 3. Thus \((\det G_1)^{1/n}\le3\sqrt\epsilon\). Minkowski's bound gives \(\min_{0\ne w\in R}q_1(w)\le n(\det G_1)^{1/n}<1\).

Throughout the segment, \(q_t(w)\le1\) implies \(q_0(w)\le n^4\). Only finitely many integral words enter. Initially every nonroot has \(q_0(w)\ge2\), so the first tie occurs at \(0<t_*<1\). At that parameter the old roots and at least one new word all have cost 1. Each entering word's affine cost decreases strictly through 1. An excluded sparse word has cost greater than 1 at both endpoints, so it cannot be present at the wall. For any old root \(u\), \(s(w/u)=s(w)\).

For every \(t>t_*\), an entering word costs strictly below 1. Every vector attaining this minimum still satisfies the same coefficient cap. Consequently **every shortest word of the public rational endpoint** satisfies the quotient lower bound, even though the endpoint itself can be constructed without computing \(t_*\).

At the wall the power-basis vectors are shortest and form an integral basis. In an orthogonal integral decomposition every shortest vector belongs wholly to one summand. Consecutive basis vectors have nonzero inner product by the lag-1 choice and \(t_*>0\). Hence all basis vectors would belong to the same summand, proving ordinary indecomposability.

Any entering word gives
\[
                     t_*=\frac{q_0(w)-1}{q_0(w)-q_1(w)} .
\]
Both energies have polynomial numerical size, and \(q_1(w)\) has denominator dividing \(n^{10}\). This proves the stated entry-size bound for the wall form. A common integer scaling is also available. The procedure constructs the rational segment. Finding the exact wall parameter from the segment requires finding or otherwise certifying an entering constraint; the proof establishes its bit length.

An earlier marked-wall theorem counts incident faces or uses increased ring rank. An earlier sparse-incumbent result starts with a supplied vector which may fail to be shortest. Here the roots and entering words are simultaneous true minima on a free unary lattice. [Earlier marked-wall result](../../MARKED_RYSHKOV_WALL.md) · [Sparse-incumbent result](SPARSE_INCUMBENT_FRACTIONS.md)

## Products of proposed moves

Start from any old root and multiply by sparse rational polynomials and their inverses. Count every coefficient position in every factor, including repetitions, and call the total \(S\). With the same high probability, every chain reaching an entering word uses at least \(c' n/(\log n)^2\) positions in total. The bound also holds for a chain reaching any shortest word strictly after the first change. The intermediate elements may have arbitrary energy and rational coefficient height.

For \(S\le n\), ordering and assigning the coefficient positions to numerator and denominator factors gives \(n^{O(S)}\) patterns. On a fixed pattern the expanded numerator and denominator have coefficient polynomials of degree at most \(S\) in at most \(S\) scalar parameters. The determinant and adjugate comparisons above now have degree at most \(nS\). Warren's bound again counts at most \(n^{O(S)}\) integral final words in the box. The same lower-tail estimate and union bound give the claim after decreasing the absolute constant. This bound permits polynomially many moves in a quasipolynomial-time computation. [Independent audit](DENSE_FIRST_WALL_AUDIT.md)

An entering word also satisfies \(q_0(w)\ge |\operatorname{supp}w|\ge s(w)>s_0\), where \(s_0=c n/(\log n)^2\). Since \(q_1(w)>0\) and the wall energy is one, \(1-t_*<1/s_0\). Half the eigenvalues of the wall Gram are at most \(1/s_0+3n^{-4}\), and every eigenvalue is at most three. Consequently its minimum divided by its squared determinant scale is \(\Omega(\sqrt n/\log n)\). Even at this growing normalized minimum the supplied roots still solve shortest-vector search *at* the wall. The additional information needed for continuation is a new word that beats them immediately afterwards.
