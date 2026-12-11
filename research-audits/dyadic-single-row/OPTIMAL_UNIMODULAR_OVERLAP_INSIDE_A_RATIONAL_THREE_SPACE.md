# Optimizing unimodular overlap inside a rational three-dimensional space

Let \(T,R\) be commensurable integral unimodular lattices in a positive definite rational quadratic space. Set \(A=T\cap R\), \(W=T+R=A^\#\), and \(\Delta=[T:A]\). Given any rational three-dimensional subspace \(S\), one can find a rational isometry \(Q\) fixing \(S^\perp\) pointwise that minimizes \([R:R\cap QT]\) over **all** such isometries. The algorithm makes thirty exact four-dimensional closest-vector calls and uses polynomially many bit operations in the original lattice and subspace data. It returns the isometry and the exact index. Both signs of the determinant are included. Each change carries the source shortest words and their grades by an explicitly invertible map. The choice of \(S\) can depend on the input. The theorem gives no general bound on the minimum achievable index. [One-dimensional descent and its scope](EXACT_OVERLAP_DESCENT_BY_ORDINARY_REFLECTIONS.md)

## The six integer coordinates

Choose a basis \(z_1,z_2,z_3\) of \(Z=W\cap S\), write \(z_i=t_i+r_i\) with \(t_i\in T,r_i\in R\), and form
\[
 G_{ij}=\langle z_i,z_j\rangle,\quad B_{ij}=\langle z_i,t_j\rangle-G_{ij}/2,
 \quad H=B+B^t,\quad J=B-B^t,\quad M=G+J.
\]
Here \(H_{ij}=\langle t_i,t_j\rangle-\langle r_i,r_j\rangle\) is integral. All bases and splittings above come from integer linear equations. Consider pairs \(t\in T,r\in R\) with \(t+r\in S\). Write \(x\) for the three coefficients of \(t+r\) in \(Z\). If \(b_i=\langle z_i,t-(t+r)/2\rangle\), then \(b\in Bx+\mathbb Z^3\), and every such value occurs. Indeed the different lifts of \(x\) differ in \(t\) by \(A\), and \(\operatorname{pr}_S A=Z^\#\), since \(Z\) is primitive in \(A^\#\). In the coordinates \(w=2b-Jx\) the full pair lattice becomes exactly
\[
       x,w\in\mathbb Z^3,\qquad w\equiv Hx\pmod2.                 \tag{1}
\]
The projections \(t_S,r_S\) have coefficient vectors \(G^{-1}(Mx+w)/2\) and \(x-G^{-1}(Mx+w)/2\). Their squared norms agree precisely when \(x^t w=0\).

The equation \(Qt=-r\) for an orthogonal map fixing \(S^\perp\) restricts \((x,w)\) to a maximal totally isotropic rational three-space for \(x^t w\). Conversely each such space gives exactly one map: on it projection to \(t_S\) is injective by equality of the two positive norms, so interpolate \(Q t_S=-r_S\) on a rational basis of three pairs and extend by the identity. Every solution to (1) on that space lifts to an actual pair with \(Qt=-r\), since \(t+r\in S\) ensures \(t_{S^\perp}=-r_{S^\perp}\).

Let \(N_Q\) be the image of the integral pairs on this plane in the physical coordinates \(t_S\). The lattice \(T\cap Q^{-1}R\) projects onto \(N_Q\) with fixed kernel \(A\cap S^\perp\). For the identity the image is \(Z^\#\). Taking the two covolumes and using unimodularity gives
\[
                [R:R\cap QT]/\Delta=\sqrt{\det G}\,\operatorname{covol}(N_Q).
                                                               \tag{2}
\]

## Two descriptions by primitive four-vectors

Identify \(\bigwedge^2\mathbb Q^4\) with \((x,w)\) by mapping \((s,v)\wedge(a_0,a)\) to \((sa-a_0v,v\times a)\). The coordinate map identifies the standard integer lattices and the wedge square is twice \(x^tw\) times the volume element. Every maximal null space is either \(u\wedge\mathbb Q^4\) for a line \(u\), or \(\bigwedge^2 H_0\) for a three-space \(H_0\subset\mathbb Q^4\). To see this, every nonzero null bivector is decomposable by the four-dimensional Pfaffian identity. Two independent members define meeting two-planes with common line \(D\) and three-dimensional sum \(E\). A third plane meeting both either contains \(D\) or lies in \(E\). If one misses \(D\), then any plane through \(D\) meeting it and the first two also lies in \(E\). The two alternatives yield the asserted descriptions by dimension. All the spaces used are rational. Standard Hodge duality on \(\mathbb Q^4\) interchanges the two cases and swaps \(x,w\) in these coordinates.

In the first case take a primitive integer representative \(u=(s,v)\in\mathbb Z^4\) of the line. All the integer bivectors on its plane are exactly \(u\wedge\mathbb Z^4\), since \(u\) extends to a unimodular basis. For the second case swap the two triples in this description. For either choice let \(r(u)\) be the rank over \(\mathbb F_2\) of the map taking \((a_0,a)\) to \(w-Hx\) in the chosen description. It depends only on \(u\bmod2\). Imposing (1) multiplies the physical covolume of the full integer bivectors on the plane by \(2^{r(u)}\).

For each skew matrix use the convention \([j]_\times y=j\times y\). In the first case take \(D=G,[j]_\times=J,c=1\). In the swapped case take \(D\) and \([j]_\times\) to be the symmetric and skew parts of \(M^{-1}\), and \(c=\det M\). Indeed \(M\) is invertible with positive determinant, and \(D=M^{-t}GM^{-1}\) in the swapped case is positive definite. The exact index for either case is
\[
  \boxed{\displaystyle [R:R\cap QT]/\Delta
    ={2^{r(u)}c\over 8}\left(s^2\det D+(sj+v)^tD(sj+v)\right).}        \tag{3}
\]

For \(s\ne0\), in the first representation \(w=[v]_\times x/s\) and the allowed \(x\) form \(s\mathbb Z^3+\mathbb Z v\), of index \(s^2\) by primitivity. The physical projection has determinant in coefficient coordinates \(\det(M+[v]_\times/s)/(8\det G)\). In the swapped representation its numerator matrix has determinant \(\det M\det(M^{-1}+[v]_\times/s)\). The identity \(\det(D+[b]_\times)=\det D+b^tDb\) for symmetric positive \(D\) follows by expansion. Taking physical volume and applying (1) and (2) proves (3). For \(s=0\), \(v\) is primitive, \(x=-a_0v\), and \(w=v\times a\) ranges over the integer orthogonal complement of \(v\) in the standard cube. The latter assertion follows by extending the primitive covector to a unimodular basis, or by the minors of the cross-product matrix. The cross product of an oriented basis of this complement is \(\pm v\). Thus the relevant determinant on the three generators before the factor \(1/8\) is \(v^tDv\), with the same factor \(c\) in the swapped case. This also proves (3) at \(s=0\).

The expression inside the parentheses is a positive rational quaternary quadratic form. Solve its shortest-vector problem on each of the fifteen nonzero parity classes by exact CVP in \(2\mathbb Z^4\). A minimizing vector in a class is primitive: any common prime factor would be odd and division would keep its parity and decrease the norm. The parity factor in (3) is fixed over the class. Taking the least of the thirty costs and recovering the corresponding rational map therefore gives the global optimum on the written three-space. Integer linear algebra in the ambient dimension and a fixed number of fixed-dimensional rational quadratic optimizations take polynomial bit time. Solving the rational graph on three independent bivectors explicitly returns \(Q\); its inverse transports any word found in the new chart. The final index is checkable by a fresh lattice intersection.

## Checks on noncoordinate subspaces

Take \(R=\mathbb Z^5\) and let \(s_v\) denote reflection with normal \(v\). Set \(v=(1,2,1,3,4), w=(2,1,1,0,2), f=(1,0,-2,1,1), g=(1,1,1,0,0)\). For \(S=\operatorname{span}(v,w,f)\), direct rational Hermite normal forms give the following initial and optimized indices.

| Source | Initial | Optimal on \(S\) |
|---|---:|---:|
| \(s_v R\) | 31 | 1 |
| \(s_v s_w R\) | 155 | 1 |
| \(s_v s_w s_g R\) | 465 | 3 |

The third optimum also has a short lower certificate: the integral vector \((5,-16,6,7,0)\) is fixed by every candidate, and its pairing with \(s_v s_w s_g e_1\) is \(25/3\). For the different space \(S'=\{(a,b,-a-b,c,-c)\}\) and source \(s_vR\), the optimum remains 31 because \(g\) is fixed and \(\langle g,s_v e_1\rangle=23/31\). On each example the direct overlap computation agreed with (3) for both descriptions of all primitive four-vectors with entries from \(-2\) through \(2\), including those with \(s=0\). Enumerating the quaternary forms through the identity index gave the displayed optima. The general minimum-overlap theorem also permits movement spaces of higher dimension. [Isotropic flag search](EXACT_OVERLAP_BY_SHORTEST_ISOTROPIC_FLAGS.md)
