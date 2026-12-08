# Exact closest vectors in strictly diagonally dominant unary cyclotomic lattices

Alexander Kolpakov

Exact closest-vector decision for a half-integral target is NP-hard on the free rank-one module \(R_N=\mathbb Z[X]/(X^N+1)\), for \(N\) a power of two, when the input supplies a strictly diagonally dominant, integral, invariant Gram matrix in the power basis. The Gram matrix encodes the graph through its off-diagonal entries. On every instance of the reduction, the unshifted shortest vectors are precisely the \(2N\) signed power-basis elements.

## Encoding a graph in the Gram matrix

Let \(H\) be a simple undirected graph with \(v\ge1\) vertices and \(m\) unweighted edges. Set \(a_i=i+2v i^2\) for \(1\le i\le v\), and let \(N\) be the smallest power of two strictly greater than \(2a_v\). The positions have distinct positive differences. Indeed, for \(i<j\), writing \(h=j-i\) gives
\[
 a_j-a_i=h+2v h(i+j).
\]
The residue modulo \(2v\) determines \(h\), since \(1\le h<v\). The difference then determines \(i+j\) and thus the ordered pair. All these positive differences are strictly less than \(N/2\).

Use the basis \(e_0,\ldots,e_{N-1}\) of \(R_N\) and the standard mark \(J\) of multiplication by \(X\). Thus \(Je_k=e_{k+1}\) away from the last index, \(Je_{N-1}=-e_0\), and \(J^N=-I\). For each edge \(e=\{i,j\}\), \(i<j\), put \(d_e=a_j-a_i\). Set
\[
 c=2m+1,\qquad G=cI+\sum_{e\in E(H)}(J^{d_e}+J^{-d_e}),\qquad
 t=\frac12\sum_{i=1}^v e_{a_i}.
\]
The symmetric integer Gram \(G\) satisfies \(J^{\mathsf T}GJ=G\). Each row has \(2m\) off-diagonal entries of absolute value one, since the shifts have distinct offsets modulo \(N\). Its diagonal dominance margin is one. Positive definiteness also follows from
\[
 G=I+\sum_e (I+J^{d_e})^{\mathsf T}(I+J^{d_e}).
\]
Among the selected positions \(a_i\), the Gram entry for \(i<j\) equals \(+1\) exactly when \(\{i,j\}\) is an edge, and equals zero otherwise. A shift wrapping around the end would require a positive difference \(N-d_e>N/2\) between selected positions.

## Exact clamping at the target

Write \(q(z)=z^{\mathsf T}Gz\). As \(x\) ranges over \(R_N\), the doubled residual \(z=2(x-t)\) ranges over all integral vectors odd at the selected positions and even elsewhere. The squared distance from \(t\) is one quarter of the minimum of \(q(z)\) in this parity class.

For each coordinate \(k\) set \(A_k=|z_k|\), \(b_k=A_k\bmod 2\) in \(\{0,1\}\), \(\widehat z_k=\operatorname{sgn}(z_k)b_k\), and \(\Delta_k=A_k^2-b_k^2\). Integrality gives \((A_k-A_l)^2\ge(b_k-b_l)^2\), since mixed parities require a difference of absolute value at least one. Hence
\[
 2(A_kA_l-b_kb_l)\le\Delta_k+\Delta_l.
\]
The sign of each surviving coordinate is preserved, so the change in the \(kl\) cross term from \(\widehat z\) to \(z\) is bounded below by \(-|G_{kl}|(\Delta_k+\Delta_l)\). Summing gives
\[
 q(z)-q(\widehat z)\ \ge\
 \sum_k\left(G_{kk}-\sum_{l\ne k}|G_{kl}|\right)\Delta_k
 =\sum_k\Delta_k .
\]
Clamping preserves the parity class and strictly decreases the energy whenever it changes the residual. Consequently every nearest residual is zero off the selected positions and has a sign \(\sigma_i\in\{-1,1\}\) at each \(a_i\). For these signs the energy is
\[
 q(\widehat z)=cv+2\sum_{\{i,j\}\in E(H)}\sigma_i\sigma_j
              =cv+2m-4\,\operatorname{cut}_H(\sigma).
\]
It follows that
\[
 \operatorname{dist}_G(t,R_N)^2=\frac{cv+2m}{4}-\operatorname{MaxCut}(H).
\]

Given an integer \(k\), a cut of size at least \(k\) exists precisely when the squared distance is at most \((cv+2m)/4-k\). A closest vector also gives a maximizing cut, with vertex \(i\) labeled by \(x_{a_i}=(1+\sigma_i)/2\). The degree \(N=O(v^3)\), the Gram entries use \(O(\log(m+2))\) bits, and the dense Gram, mark and target can all be written in deterministic polynomial time. Thus any exact all-target solver for this marked metric family also solves unweighted MaxCut under a polynomial-size reduction. The decision hardness uses the NP-completeness of Simple Max Cut. [Garey, Johnson and Stockmeyer, *Some simplified NP-complete graph problems*](https://doi.org/10.1016/0304-3975(76)90059-1).

## The unshifted first shell

For each used \(0<d<N/2\), multiplication by \(1+X^d\) is injective over \(\mathbb Q\). Indeed \(X^N+1\) is irreducible for dyadic \(N\), and \(1+X^d\) has smaller degree. For nonzero \(x\in\mathbb Z^N\), the integral vector \((I+J^d)x\) is therefore nonzero. Its coefficient sum is even, since \(J^d\) permutes coordinates modulo two. Its ordinary squared coefficient norm is at least two. The displayed factorization of \(G\) now yields
\[
 q(x)\ge\|x\|_2^2+2m.
\]
Every signed basis element has energy \(c=2m+1\), and every other nonzero vector has energy at least \(c+1\). This gives the full unshifted shell directly and places the reduction entirely in arbitrary-target CVP. The proof of hardness uses the graph-dependent parity class and requires no promise that it contains an unshifted shortest vector. The same binomial lower bound underlies the more general unary first-shell computation. [Hidden diagonal dominance](../../HIDDEN_DIAGONAL_DOMINANCE.md).
