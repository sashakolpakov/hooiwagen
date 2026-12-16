# A complete shell from a rotated radius test

The 64 integer HNF rows define the kernel of evaluation at the displayed root modulo the HNF index. The footer identifies conductor 128 and seed 2. Since the polynomial is $X^{64}+1$, multiplication by $X$ rotates the coefficients and negates the one that wraps. It preserves both the kernel and the squared Euclidean norm. Every nonzero orbit has exactly 128 elements because multiplication by a nontrivial power of a primitive 128th root has no nonzero fixed vector in its field.

Write the physical word as the row $zC$. The archived full frame has the HNF determinant and each row satisfies the original equation. Set $G=CC^t$ and $S=32768$. For the triangular integer matrix $A$ and the two nonnegative diagonal arrays $d,e$, the search energies on $z$ are

$$
F(z)=zA^t\operatorname{diag}(d)Az^t,\qquad E(z)=zA^t\operatorname{diag}(e)Az^t .
$$

Fraction-free leading principal determinants certify $F(z)\le S^2zGz^t$ for every $z$. The floating-point profile fit proposes $e$. Exact integer arithmetic certifies it.

The physical signed shift induces an integral coefficient matrix $T$ with $T^{64}=-I$. Six exact doublings check

$$
\sum_{j=0}^{63}E(zT^j)\ \le\ 64S^2 zGz^t .
$$

Thus for every original word of grade at most $B$, one rotation has both search energies at most $S^2B$. The absolute coordinate bounds $z_i^2\le B(G^{-1})_{ii}$ also hold for that rotation. The tree enumerates both closed integer ellipsoids with the highest nonzero coefficient positive, since the inequalities are unchanged by negation. The walk orders values around the nearest integer and stops on either side after its monotone cost exceeds budget. All values that survive the two lower bounds are repriced in original coordinates.

A shard hashes the top eleven signed coefficients modulo 16. This partitions every sign-normalized complete candidate. Each completed shard includes all paths with its specified residue. A verified smaller word can lower the radius in pending shards. The global minimum is at most every attained upper bound, so every first orbit still has a representative tested. Taking the minimum of the retained original grades and adjoining signed rotations to all the hits at that grade recovers the entire original shell.

The executable bounds absolute sums before using its fixed-width center cache. The clamped residual $r$ satisfies $r^2\max(d_i,e_i)\le S^2B$. Both budgets are reduced only after the corresponding checks. The cache propagates changed suffix positions even when a shard skips a subtree. The output replay recomputes the grades, signed rotations and original HNF congruences using Python integers.
