# Exact shortest-vector search on block supports

Write \(\mu(L)=\min_{0\ne x\in L}q(x)\), where \(q\) is squared coefficient length. A dense graph over a large modulus can admit exact search on small sets of coefficient positions. The same bound gives a search algorithm inside a specified primitive affine coset under the kernel-gap promise.

## The support bound

Let \(L\subset R_n^r\) be a full coefficient submodule, with \(R_n=\mathbb Z[X]/(X^n+1)\) and \(n\) a power of two. Choose \(m\mid n\), put \(d=n/m\), and write \(x=\sum_{i<d}X^i x_i(X^d)\). These \(d\) blocks are orthogonal. Let \(P\subset R_m^r\) be the projection onto block zero and \(C=L\cap R_m^r\) the lattice of words supported there. Rotation transports all the block projections and shortenings isometrically. Compute
\[
             g=\mu(P),\qquad u=\mu(C)
\]
and a one-block word of energy \(u\). Projection and intersection use integer lattice arithmetic. Both SVPs have dimension \(rm\).

For any word of energy strictly below \(u\),
\[
  g\,|\{i:x_i\ne0\}|\le\sum_i q(x_i)=q(x)<u .
\]
Keep the one-block witness. For each support of size at most \(\min(d,\lfloor(u-1)/g\rfloor)\) containing block zero, compute the lattice of words supported there by taking the integer kernel of the complementary coordinate map on \(L\). Solve exact SVP in that lattice and take the best witness including the one already retained. Every improving word rotates into one of the searched supports. Equality with \(u\) requires no further search.

One can stop earlier. After all supports of size \(s\) and smaller have been searched, let \(b_s\) be the best attained energy. Stop if \(s=d\) or \((s+1)g\ge b_s\). If \(s\) reaches \(\min(d,\lfloor\mu(L)/g\rfloor)\), a global minimum has already been visited. Thus the energy ratio at the **actual minimum** controls the running time without being supplied as input.

For a maximum support size \(K\le d\), the total deterministic bit cost, including a witness, is
\[
 \operatorname{poly}(S)\left[2^{O(rm)}
       +\sum_{s=1}^{K}\binom{d-1}{s-1}2^{O(rms)}\right].        \tag{1}
\]
Here \(S\) is input bit length. Integer kernels and bases have polynomial bit length, and the restricted problem has dimension at most \(rms\). The single-exponential SVP and CVP bounds apply on its real span. [Micciancio and Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

## A specified primitive coset

Let \(\Lambda=\pi^j L\), \(\pi=1-X\), and \(D=\pi^j\delta+\pi\Lambda\) with \(\delta\notin\pi L\). Use the projection and shortening of **\(\Lambda\)** to define \(g,u\). Suppose \(\mu(\pi\Lambda)>B\), as in the primitive decision/search reduction. For \(n\ge2\) the quarter turn \(J^{n/2}\) satisfies
\[
 (1-J^{n/2})\Lambda\subseteq\pi\Lambda,\qquad
 q((1-J^{n/2})v)=2q(v).
\]
Applying it to a shortest one-block word gives \(B<2u\). Every feasible word in \(D\) therefore has at most
\[
              K=\min(d,\lfloor B/g\rfloor)
               \ \le\ \min(d,\lceil2u/g\rceil-1)
\]
nonzero blocks. These bounds include threshold equality. The coset is invariant under \(J\) since \(J\pi^j\delta-\pi^j\delta\in\pi\Lambda\). For each support containing zero **as a block index**, intersect the affine coset with the coordinate subspace by integer linear equations. Skip empty intersections. For a nonempty intersection \(w+A\), use exact CVP with target \(-w\) on \(A\), including the orthogonal part of the squared distance if the span is proper. A singleton is tested directly. Zero cannot belong to \(D\). This returns its minimum if it is at most \(B\), and otherwise certifies infeasibility at \(B\). Equation (1) applies with this \(K\). An implementation with an a priori support cap may enforce it even on off-promise inputs. [Primitive reduction](PRIMITIVE_COSET.md)

## Dense coupling in the top bits of a graph

Consider \(\Gamma_H(Q)=\{(x,e):e\equiv Hx\bmod Q\}\), of total ring rank \(r\). Suppose \(Q=tq_0\) and
\[
              H=H_0(X^d)+q_0F \pmod Q .
\]
The matrix \(F\) is arbitrary. Coefficients outside the lower ring can be tested for divisibility by \(q_0\) directly. Let \(P_0\) be the graph of \(H_0\) **at modulus \(q_0\)** over \(R_m\). Every block projects into \(P_0\). Conversely every \(v\in P_0\), multiplied by \(t\) and placed in one block, belongs to \(\Gamma_H(Q)\). Indeed \(t(e-H_0x)\) and \(q_0 F(tx)\) are both divisible by \(Q\). Thus
\[
      tP_0\subseteq C\subseteq P\subseteq P_0,\qquad
      u\le t^2\mu(P_0)\le t^2g .
\]
For ordinary SVP take \(K=\min(d,t^2-1)\) in (1). On a promised primitive search with this graph as \(\Lambda\), take \(K=\min(d,2t^2-1)\). More generally the same conclusion holds whenever \(tP\subseteq C\), a check on integer bases. Applying the criterion to \(\pi^j L\) requires the containment for that layer.

At fixed rank this gives quasipolynomial total time for \(m,t=\operatorname{polylog}(S)\), regardless of the numerical modulus or the cardinality of the residual syndrome group. In particular \(m=O(\log n)\), \(t^2=O(\log^* n)\) gives \(n^{O(\log^* n)}\operatorname{poly}(S)\). For one arbitrary dense top bit and \(m=1\), ordinary SVP needs only supports of size at most three. The complete graph reduction supplies no general bound on \(t\) or on \(\mu(L)/g\). [Unrestricted graph reduction](DYADIC_GRAPH_LIFT.md) · [Support under scalar-equivariant isometries](ORBIT_PROFILE_RIGIDITY.md)

## Why a complete affine fold has a different cost

Suppose an integral invariant lattice \(L\) contains \(v\) of odd squared length. The Gram matrix of \(v,Jv,\dots,J^{n-1}v\) has odd determinant. Indeed, modulo two it is circulant, and its row sum is \(q(v)\bmod2\). The two correlations at \(j,n-j\) cancel, and the quarter-turn correlation vanishes. A circulant over \(\mathbb F_2\) is multiplication by a polynomial modulo \(X^n+1=(X+1)^n\); odd row sum says its polynomial is a unit. In particular \(V=Rv\) has integer dimension \(n\).

If a full sublattice \(A\subseteq L\) has **bilinear** Gram divisible by \(2^b\), then
\[
  2^{bn}\mid\det\operatorname{Gram}(A\cap V)
    =[V:A\cap V]^2\det\operatorname{Gram}(V),\qquad
  [L:A]\ge [V:A\cap V]\ge 2^{bn/2}.
\]
This argument also applies when \(A\) is only an additive sublattice. Each affine translate has density at most \(2^{-bn/2}\) in \(L\). A cover of all points by such classes therefore needs at least \(2^{bn/2}\) of them, even with different sublattices. The support algorithm instead uses a verified one-block upper bound to search only for a minimum. The index argument places no lower bound on the number of classes an adaptive method needs to hit just one minimum.

## Checks

For \(n=4,\ Q=8,\ H=2+4(1+X+X^2+X^3)\), the minimum is \(10\) and the best one-block energy is \(16\). At \(n=8,\ a=2^{100},\ Q=2a^2,\ H=a+(Q/2)\sum_{i<8}X^i\), the minimum is \(2a^2+2\). The replay searches eight nonzero local pairs on this 202-bit modulus. Four small fixtures agree with complete residue enumeration. An independent coefficient-ball search checks the promised degree-two instance at \(B=9\), distinguishing both bits of the specified primitive coset. Lean checks the support inequality, incumbent logic, graph embedding and energy scaling. Equation (1) and its lattice instantiation are mathematical proofs. [Lean](../formalization/BlockSupportSearch.lean) · [Exact replay](../code/experiments/block_support_search.py)
