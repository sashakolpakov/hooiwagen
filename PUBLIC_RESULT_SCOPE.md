The paper and Lean sources became public during this investigation:
[pinned release](https://github.com/anthropics/formal-math/tree/487d55985d80f85f6b749248c513ec43eae38336/lattices).
See [PUBLISHED_BOUNDARY.md](PUBLISHED_BOUNDARY.md) for the theorem audit.
The earlier [CIRG assessment](https://cirg.org/statements/1/) reported,
suppressing polynomial factors in input length,

\[
T(n,r)=n^{\operatorname{poly}(r)\log n}
\]

for attacks on certain Ring- and Module-LWE problems. The released
module-SVP guarantee is approximate. Our universal worst-case exact-SVP
objective is unchanged.

The following recurrence is our own mathematical inference about a
sufficient architecture. The actual rank-two recurrence of printed
Lemma 23.6 is recorded in the theorem audit.
With \(n=2^k\), a rank-preserving transfer costing \(n^{p(r)}\) arithmetic
operations per node and at most two calls at degree \(n/2\) would give

\[
C(n,r)\le n^{p(r)}\bigl(2C(n/2,r)+1\bigr),\qquad C(1,r)=O_r(1),
\]

\[
\log_2 C(n,r)=O\!\left(p(r)\sum_{j=1}^{k}j+k\right)
            =O(p(r)\log^2 n).
\]

If all intermediate bit lengths and gate precisions stay polynomial in
the original input length and the logarithm of this work budget, the
resulting bit/gate cost is
\(\operatorname{poly}(\ell)n^{O(p(r)\log n)}\).
The transfer must include state preparation, normalization, and integral
compatibility; treating any of these as a free oracle would not prove the
bound.

Ordinary restriction of scalars instead replaces \(r\) by \(2r\).
For a local cost \(n^{r^d}\), direct unrolling with this rank change gives
the exponent

\[
\sum_{i=0}^{k-1}(2^ir)^d(k-i)=\Theta(r^d n^d),\qquad d\ge1,
\]

which supplies an exponential bound rather than the desired
quasipolynomial one. The exact projection/kernel recurrence in
[RESEARCH.md](RESEARCH.md) preserves ring rank, but its affine-coset
optimization and its general-metric boundary terms do not yet have the
required transfer implementation.
