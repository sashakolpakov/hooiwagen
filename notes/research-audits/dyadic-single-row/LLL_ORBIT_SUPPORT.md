# Certifying a shortest vector by its support after a rotation

Alexander Kolpakov

Let $G$ be a positive definite integral Gram matrix in $D$ ordinary dimensions and $J$ an integral isometry with $J^n=-I$, for $n$ a power of two. Apply exact ordinary Gram–LLL and transport both matrices by its unimodular basis change. All coordinates below refer to that basis. The same certificate is valid in every integral basis.

Fix $s$ free coordinate positions $U$, and allow up to $k$ further positions. Let $E$ be diagonal with ones outside $U$ and zero elsewhere. Compute
$$
  A=\frac1n\sum_{a=0}^{n-1}(J^a)^{\mathsf T}EJ^a .
$$
If the rational matrix $(k+1)G-BA$ is positive definite, every nonzero word $x$ of squared energy at most $B$ has some rotation whose support outside $U$ has size at most $k$. Indeed the average of $E[J^ax]$ is $A[x]<k+1$. At least one rotation therefore has integer coefficient energy at most $k$ outside $U$. Its number of occupied coordinates there is no larger. The exceptional coordinates and all integer coefficient magnitudes remain unrestricted.

## The algorithm and its cost

Enumerate all $\binom{D-s}k$ sets of exactly $k$ extra positions. Each smaller support is covered. On the full integer coordinate sublattice for each set together with $U$, compute the exact shortest energy and its minimizing words. Omit the empty sublattice. Let $b$ be the least energy found. Test positive definiteness above with $B=b-1$. On a pass, no original word has smaller energy: such a word would have integral energy at most $b-1$ and some rotation would have been available in a searched sublattice. A test with $B=b$ certifies the entire first shell by taking signed rotations of all restricted vectors attaining $b$. If $s+k=D$, the whole lattice was already searched. On a decline the candidates and their verified energies are retained. No advance knowledge of the minimum is needed.

With a deterministic Voronoi solver the total bit bound is
$$
 \binom{D-s}{k}\,2^{O(s+k)}\operatorname{poly}(D,\beta),
$$
where $\beta$ is the input bit length. All first vectors of a restricted sublattice can also be recovered with one exact CVP per nonzero parity class and its negative. Two nonantipodal shortest words in the same parity class would have both their half-sum and half-difference nonzero, with squared energies adding up to just the minimum. Deterministic CVP and SVP in this dimension cost single-exponential time. [Micciancio and Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

Thus $s=O(\log^2 D)$ and $k=O(\log D)$ give strict quasipolynomial work, including an unsuccessful trial. The mark, fractional averaging and positivity tests introduce only polynomial bit costs. For example $|(J^a)_{ij}|^2\le G_{jj}(G^{-1})_{ii}$ for every power, by isometry and duality; this bound also applies after Gram–LLL. Integer arithmetic can test $n(k+1)G-BnA$ directly. Several input-chosen $U,k$ can be tried with their individual costs charged.

[The implementation](../../../code/research-audits/dyadic-single-row/lll_orbit_support.py) uses exact 3/4-Gram–LLL and exact rational Fincke–Pohst enumeration in each sublattice, reusing the repository's routines. For $h=s+k$, LLL gives squared Gram–Schmidt lengths $d_i\ge2^{1-i}d_1$. Using the first reduced column as the incumbent, each projected coordinate has at most $1+2\sqrt{d_1/d_i}$ possible integer values irrespective of its center. Hence the implemented bound is $\binom{D-s}k\,2^{O(h^2)}\operatorname{poly}(D,\beta)$, strict quasipolynomial if $s,k=O(\log D)$. It has no numerical height cutoff. The stronger $s=O(\log^2 D)$ bound above requires the single-exponential subspace routine.

The [earlier block-support search](../../BLOCK_SUPPORT_SEARCH.md) uses orthogonal blocks in known coefficient coordinates and the physical minimum of a projected block. Here an arbitrary integral coordinate chart is allowed, a small exceptional subspace is free, and an observable matrix inequality certifies that some marked rotation reaches a searched support. The [LLL prefix normalization](../global-unconditional-audit-2026-12-06/GRAM_LLL_ORBIT_CHART_NORMALIZATION.md) instead uses large Gram–Schmidt pivots and invariant cores.

## A basis-independent limit on this certificate

Write $\mu^\#$ for the squared minimum of the physical metric dual. Isometry and cyclicity of the trace give
$$
 \operatorname{tr}(G^{-1}A)=\operatorname{tr}(G^{-1}E)
  =\sum_{i\notin U}(G^{-1})_{ii}\ge(D-s)\mu^\#.
$$
The diagonal entries are the squared lengths of actual nonzero dual basis vectors. The positive definiteness test for $B=b-1$ therefore requires
$$
   k+1>\frac{(b-1)\operatorname{tr}(G^{-1}A)}{D}
       \ \ge\ \frac{(\mu-1)(D-s)\mu^\#}{D}.
$$
The first trace is computable even without $\mu$ or $\mu^\#$. In particular if $G$ is integral unimodular, its lattice equals its dual. On the [unimodular ideal classes with $\mu\ge cD$](../../IDEAL_CLASS_MINIMUM.md), the right side grows quadratically in $D$ for $s=o(D)$. It exceeds $D$ eventually in every integral chart. The direct full-dimension fallback remains available. This limitation concerns the sufficient matrix test; a shortest word might still have an affordable support.

## Exact controls

Run `python3 -B research-audits/dyadic-single-row/lll_orbit_support.py --nonaxis`. In degree eight the cube with just its first coordinate free ($k=0$) gives all sixteen signed axes after a single one-dimensional search; the unaveraged full-shell strict inequality fails on this example. On $3I-J-J^{\mathsf T}$ searching singles certifies energy three, while searching pairs certifies the complete shell. Both calculations give trace $168/47$.

On the existing [degree-16 non-axis control](affine-orbit-unit-control/README.md), singles produce energy 100 and both tests decline. Taking the first eight reduced coordinates free and four more positions certifies energy 90 and all 32 shortest words. This run checks 70 sublattices and visits 19,096 enumeration nodes. The single-coordinate trial checks 16 sublattices and visits 64 nodes. The support tests use only the written Gram and mark; comparison with the known shell is post hoc.
