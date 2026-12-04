# An affine representative of every signed root orbit

Let $n\ge 2$ be a power of two, $R=\mathbb Z[X]/(X^n+1)$, and $L$ a torsion-free $R$-module of rank $r$, given in an additive integer basis with root action $J$. Write $D=rn$, $\pi=1-X$, and $\Pi=\mathrm{Id}-J$. Suppose the positive definite metric is invariant under $J$. One can construct at most $rn/2$ affine lattice cosets such that each signed root orbit of shortest vectors meets their union **exactly once**. Inside each specified primitive stratum the cut saves a factor of $2n$, with no probability loss. The cosets and a basis of each of their underlying lattices have polynomial bit complexity. Finding a shortest point inside them is a further task.

## The valuation and the local coordinates

Set $I=J^{n/2}$, so $I^2=-\mathrm{Id}$ and $I$ is an isometry. Then $y$ is orthogonal to $Iy$, and $q((1+I)y)=2q(y)$. Thus a shortest nonzero $f$ cannot belong to $(1+I)L$. The unique prime of $R$ above two is $(\pi)$, $(2)=(\pi)^n$, and $1+X^{n/2}=1+i$ has absolute norm $2^{n/2}$. Hence $(1+i)=(\pi)^{n/2}$. For some unique $0\le v<n/2$ we can write $f=\Pi^v u$, $u\in L\setminus\Pi L$. The same computation below applies to every vector of those valuations. In branch $v$ the energy to use on $u$ is $q(\Pi^v u)$. All powers of $J$ commute with this transport.

Choose $e_1,\ldots,e_r\in L$ whose reductions give a basis of $L/\Pi L$ over $\mathbb F_2$. For an input specified by integer matrices, row reduction modulo two gives these lifts by extending a basis of the image of $\Pi\bmod 2$ with additive basis columns. Indeed $2L\subseteq\Pi L$, and the quotient has dimension $r$ since $\lvert\det(\Pi)\rvert=2^r$. The characteristic polynomial of $J$ is $(T^n+1)^r$.

Put $S=R/4R$. The chosen elements give an $S$-basis of $L/4L$. To see surjectivity, express any element in their span modulo $\pi$, divide the remainder by $\pi$, and repeat for $2n$ digits. Now use $|S^r|=|L/4L|=4^{rn}$. This argument does not require a global free module basis. The powers $1,\pi,\ldots,\pi^{n-1}$ form an integral power basis of $R$, as the substitution $\pi=1-X$ is unit triangular up to diagonal signs. For each $e_j$ take the $n$ columns $e_j,\Pi e_j,\ldots,\Pi^{n-1}e_j$. The resulting $D\times D$ integer matrix has odd determinant. Invert it modulo four to read the desired coordinates of $u$.

## The affine cuts

In those local coordinates let $j$ be the first module coordinate with odd constant term, and write that coordinate as $\sum_{i<n}u_i\pi^i\bmod4$. Earlier module coordinates must have even constant term. For each $a=1,2,4,\ldots,n/2$, choose arbitrary bits $e_a,c_{a,i}$ for $i<a$. Impose

$$
u_0\equiv1\pmod4,\qquad
u_a+\sum_{i<a}c_{a,i}u_i\equiv e_a\pmod2.
$$

Each choice specifies one affine coset in $u$ and hence one in $f=\Pi^v u$. Integer normal forms compute the coset and its full-rank lattice. For a fixed branch the index in $L$ for $f$ is $2^{rv}\,2^{j-1}\,4n$, with $j$ numbered from one. The index counts the valuation transport and the pivot restrictions as well as the orientation. Relative to the same valuation and primitive-pivot stratum, the fraction is $1/(2n)$.

To prove uniqueness of the representative, work first modulo two where $R/2R=\mathbb F_2[\pi]/(\pi^n)$. Multiplication by $X^a=(1-\pi)^a=1+\pi^a$ for a dyadic $a<n$ toggles coefficient $u_a$, since $u_0$ is odd. It preserves all lower coefficients and the index $j$. Process the powers of two in increasing order, multiplying by $X^a$ exactly when the corresponding row needs to be toggled. The resulting bits determine the rotation exponent modulo $n$ uniquely, since the least differing exponent bit toggles its row. The remaining sign changes $u_0\bmod4$ from 1 to 3 or conversely and preserves every binary equation. Exactly one signed power therefore works. This also proves the saving when the original binary word before division had a shorter period.

For the unconditioned primitive unit in one module coordinate, any transversal covering all $2n$-element orbits must contain at least this fraction of the residual set. The new affine lattice can fail to be $J$-stable. A successive search that keeps its preceding cuts needs to account for the rotations already consumed.

## Choosing a cut from a failed binary panel

Fix a valuation and pivot. Suppose a failed panel projects to an affine set $w+W$ of binary coefficient vectors in the pivot coordinate. Echelonize $W$ by its *lowest* nonzero index. There exists a row $\ell_a=[\pi^a]+\sum_{i<a}c_i[\pi^i]$ annihilating $W$ exactly when $a$ is absent from the echelon pivots. If a vector first appears at $a$, its value under that row must be one. If $a$ is absent, set the coefficient at $a$ to one, all higher coefficients to zero, and solve the lower pivot equations in decreasing pivot order. Now request $1-\ell_a(w)$. The whole projected panel is excluded, and the orientation proof above still retains one representative of every orbit. An empty projected intersection suffices even for a panel with further conditions in other coordinates.

Distinct failed panels can be assigned distinct eligible dyadic depths by bipartite matching. The rows at the matched depths can be chosen independently. Conversely, if $W$ has leading pivots at **all** the dyadic depths, its image under any such tuple of binary rows has full rank. The restriction to vectors with those pivots is triangular with diagonal one. Every tuple of desired values is attained in $w+W$. This last statement concerns the binary orientation tests. A separately supplied constraint modulo four can carry extra information.

## Replay

Run the linked script with python-flint. It exhausts the full quotients modulo four in degrees two and four, including a rank-two module in a mixed integer basis, and reconstructs the local frame from the action alone. A separate degree-eight native example computes a shortest word before testing the valuation and the recovered representative. A binary test selects a nonstandard orientation row from a failed panel and checks all unit words. The free test modules exercise the local computation. The argument above covers nonfree inputs. [Exact replay](experiments/signed_root_transversal.py)
