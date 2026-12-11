# Searching a tensor section by groups of coordinates over a subfield

Let $L$ be the actual input lattice, with squared norm $G$, ordinary rank $N$, and an explicitly known vector space structure on $L_{\mathbb Q}$ over a field $E$ of degree $e$. Write $m=N/e$. For a marked dyadic cyclotomic input, each cyclotomic subfield in the dyadic tower acts by the corresponding power of the given mark. One can also use the field action transported into a primitive tensor section by its given inverse. The objective in this note is always the original $G$.

Take a finite, spanning list of nonzero $E$-linear functionals $A_i:L_{\mathbb Q}\to E$. For example, restrict the coordinates of a supplied tensor presentation to the section, writing field elements in a basis over $E$. Delete zero restrictions. Equip each output with a positive rational quadratic form $h_i$ on its $e$ ordinary coordinates, and choose rational $w_i>0$ satisfying the checkable matrix inequality
\[
                    \sum_i w_i A_i^*h_i A_i\preceq G.                 \tag{1}
\]
Here $A_i^*h_i A_i$ denotes the ordinary pullback of the form. An isometric tensor presentation gives (1) for its orthogonal coordinate blocks. In an approximate presentation with known upper comparison, rescale the pulled-back tensor metric by that comparison. All the costs below include the written list and its bit length. Arbitrary coefficient sizes and nonfree input modules are allowed.

## A finite certificate for the original minimum

Compute a basis of the attained image $J_i=A_i L$ by integer normal forms on the original basis. This is a rank-$e$ lattice since $A_i$ is nonzero and $E$-linear. Set $d_i=\min_{0\ne y\in J_i}h_i[y]$. Exact ordinary SVP in dimension $e$ computes each rational $d_i$ in $2^{O(e)}\operatorname{poly}(\beta)$ bit time. This call and the terminal calls use the deterministic Voronoi algorithm, whose tests use inner products. [Micciancio and Voulgaris](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf)

Give row $i$ capacity $c_i=w_i d_i$. A basis is a set of $m$ functionals independent **over $E$**. Put masses $p_B\ge0$ on bases, with $\sum_{B\ni i}p_B\le c_i$. Maximize $s=\sum_B p_B$. An optimal rational packing with at most the number of rows of nonzero masses can be computed in polynomial bit time. The dual has a minimum-weight basis separation oracle, implemented by sorting and rank tests over $E$. This is the usual fractional matroid basis packing, also used for ordinary scalar readings. [Earlier scalar algorithm and LP details](SIGNED_ROW_BASIS_SEARCH.md)

For every $x\in L$,
\[
 \sum_B p_B\,\#\{i\in B:A_i x\ne0\}
 \ \le\sum_i w_i d_i\,\mathbf 1_{A_ix\ne0}\le G[x].             \tag{2}
\]
Thus on one supported basis at most $\lfloor G[x]/s\rfloor$ packets are nonzero. For each such basis and each subset $T\subseteq B$ of size at most $k$, compute the **actual** lattice $L\cap\bigcap_{i\in B\setminus T}\ker A_i$ by an integer kernel. Its ordinary rank is $e|T|$. Skip rank zero and run exact SVP in the original Gram on every other lattice. Keep the least original energy and a word realizing it. The algorithm never enumerates the possible values on $T$.

Start at $k=1$ and increase $k$. If the current incumbent has energy $b<(k+1)s$, any better word would already have appeared in a tested section by (2). The incumbent is therefore globally shortest. At $k=m$ the full original lattice is tested and the algorithm terminates unconditionally. Writing $\mu=\mu(L,G)$ and $k_* = \min(m,\lfloor\mu/s\rfloor)$, it stops by $k_*$. Indeed every nonzero word has at least one nonzero reading on every basis, so $s\le\mu$. With $P$ written rows the total cost is bounded by
\[
             (m+1)^{O(k_*)}\,2^{O(e k_*)}\operatorname{poly}(P,N,\beta).
\]
The bit-length exponent is fixed. This is a deterministic section optimizer at the desired bound whenever $P$ is polynomial in the original input, the arithmetic heights are polynomial in that input, and $k_*(e+\log(m+1))=O_r(\log^2(2n))$. Support detection here uses a whole-source energy certificate. There is a separate support search on a cyclic tensor when sparsity is promised only on one minimizer. [Sparse support on an actual section](EXACT_SHORTEST_WORD_SEARCH_ON_SPARSE_SUPPORTS_IN_CYCLOTOMIC_TENSOR_SECTIONS.md)

For an explicit dyadic example write $i=\zeta^{n/2}$, $E=\mathbb Q(i)$, and consider the section $(z,(M+i)z)$ for $z\in R$ with the cubic metric, $M$ any positive integer. Use the $n/2$ coordinates over $\mathbb Z[i]$ on each track. Each first-track image is $\mathbb Z[i]$ and each second-track image is $(M+i)\mathbb Z[i]$, with squared minima $1$ and $M^2+1$ in the Gaussian metric. The real and imaginary scalar readings on the second track both have gcd one. The two full track bases can be packed with masses $1$ and $M^2+1$, respectively. Since $\mu=M^2+2$, the algorithm terminates at $k=1$ for any binary $M$. The ordinary ambient cube has minimum one. This example also has a direct scalar solution. It illustrates precisely which information is gained from the actual two-dimensional images.

## A limit on every choice of these measurements

Let $L^\#$ have the dual Euclidean metric, and let $\gamma_e$ be the ordinary Hermite constant in dimension $e$ for squared length over squared determinant scale. Every packing above satisfies
\[
                         s\,\mu(L^\#)\le \gamma_e^2.                \tag{3}
\]
In particular this bound permits the rows, the output metrics, the weights and the tensor coordinates all to depend on the original Gram. To see it, work temporarily in real orthonormal coordinates for $G$ and $h_i$. The pullback of $J_i^\#$ by the adjoint map is a rank-$e$ sublattice of $L^\#$, since all pairings with $A_i L$ are integral. The volume change on this image gives
\[
   \sqrt{\det(A_i A_i^*)}
       =\operatorname{covol}(J_i)\,\operatorname{covol}(A_i^*J_i^\#)
       \ \ge\ (d_i\,\mu(L^\#)/\gamma_e^2)^{e/2}.
\]
Apply arithmetic-geometric mean to the $e$ positive eigenvalues and sum the weighted traces using (1). This yields
\[
    N\ge\sum_i w_i\operatorname{tr}(A_i A_i^*)
       \ge (e\mu(L^\#)/\gamma_e^2)\sum_i w_i d_i
       \ge (e\mu(L^\#)/\gamma_e^2)\,m s,
\]
which proves (3). For $e=1$ this specializes to the scalar dual-minimum bound. [Exact strides on the source](SIGNED_ROW_AFFINE_AND_NONLINEAR.md)

On the self-dual dyadic examples with $\mu\ge cN$, it follows that $\mu/s\ge c^2N^2/\gamma_e^2$. The elementary Minkowski cube bound gives $\gamma_e\le e$. For $e$ polylogarithmic in $N$, the resulting upper bound on the number of nonzero packets needed in (2) is vacuous for large $N$. An early small-support discovery can still find a first. Equation (3) limits the **certificate** that makes such a discovery exhaustive, and leaves open tests that apply only at the first grade. [High-minimum dyadic examples](../../IDEAL_CLASS_MINIMUM.md)
