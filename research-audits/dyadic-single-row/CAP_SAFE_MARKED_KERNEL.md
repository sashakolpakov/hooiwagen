# Removing coordinates that vanish on the entire capped ball

Alexander Kolpakov

Let \(G\) be a positive definite integral Gram matrix in a written basis of \(\mathbb Z^D\). Let \(J\) be an integral isometry with \(J^n=-I\), where \(n\) is a power of two and \(D=nr\). Let \(B\) be a rational squared-energy cap containing a nonzero incumbent. The following single deterministic polynomial-time computation returns a saturated marked sublattice and an integral inclusion into the original lattice. The inclusion identifies the two **complete** balls through \(B\), including their boundaries, ties, and the incumbent. The computation uses the dual-coordinate Cauchy bound and the standard operation of taking the largest invariant subspace inside a given subspace. [Coordinate bound used by Ritz search](PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md) · [Earlier marked invariant-core reductions](../global-unconditional-audit-2026-12-06/GRAM_LLL_ORBIT_CHART_NORMALIZATION.md)

## Construction and guarantee

Form the index set \(Z=\{i:B(G^{-1})_{ii}<1\}\). Stack the rows \(e_i^{\mathsf T}J^t\) for \(i\in Z,\ 0\le t<n\) in an integer matrix \(A\), and compute a column basis \(P\) of its full integer kernel. For an empty row set take \(P=I\). The output Gram is \(P^{\mathsf T}GP\). Obtain the output marking \(J'\) by solving \(PJ'=JP\).

For \(q(x)=x^{\mathsf T}Gx\le B\), Cauchy–Schwarz gives
\[
 |x_i|^2\le q(x)(G^{-1})_{ii}\le B(G^{-1})_{ii}.
\]
Every flagged integer coordinate is therefore zero. The strict comparison is essential at equality. Every \(J^t x\) is also an integer word of the same energy, so \(Ax=0\). Conversely the inclusion preserves energy on every kernel word. Consequently restricting to this kernel preserves the entire capped ball and the exact minimum.

Write \(V=\ker_{\mathbb Q} A\). Shifting the powers of \(J\) preserves all defining conditions, using \(J^n=-I\) at the endpoint. Thus \(JV=V\), and \(V\) is the largest invariant rational subspace contained in the indicated coordinate hyperplanes. Its integer lattice \(V\cap\mathbb Z^D\) is saturated. The marking acts bijectively on it, since \(J^{-1}=-J^{n-1}\) is integral. Hence \(J'\) exists uniquely with integral entries, and it satisfies the same isometry and power identities. The polynomial \(X^n+1\) is irreducible over \(\mathbb Q\), so \(V\) is a vector space over \(\mathbb Q(\zeta_{2n})\). Its ordinary dimension is \(nr'\), with \(1\le r'\le r\) because the incumbent survives. This argument includes nonfree source modules and requires no ideal chart. With no flagged coordinate the output can be the whole input. With a flagged coordinate the ring rank drops by at least one.

## Bit cost

Compare the rational diagonal entries exactly by inversion or by cofactors. The matrix \(A\) has at most \(nD\) rows and \(D\) columns. For every \(t\),
\[
 |(J^t)_{ij}|^2\le (G^{-1})_{ii}\,G_{jj}
\]
by the same dual-coordinate inequality applied to \(J^t e_j\). Thus all powers have polynomial bit size in the original input, and ordinary multiplications produce the required rows in polynomial time. Integer kernel computation with Hermite or Smith normal forms yields a polynomial-bit basis \(P\) of the full kernel. Rational elimination on a full-rank minor computes \(J'\), whose integrality was proved above. Determinant bounds give polynomial bit lengths for the restricted Gram, marking and inclusion. These costs are for one invocation.

## The expensive parity track

In the public Ritz padding, the Gram is an orthogonal sum of a cheap block \(C\) and a marked expensive track. After reordering, the latter consists of four-coordinate blocks \(L(3I+K)\), where \(K=J_4+J_4^{-1}\) for a negacyclic four-coordinate shift. Since \(J_4^4=-I\), one has \(K^2=2I\). The inverse is \((3I-K)/(7L)\) and each diagonal entry is \(3/(7L)\). For the cheapest-column cap \(B\le\operatorname{tr}C\) and the prescribed \(L=32(1+\sum_{ij}|C_{ij}|)\), every expensive coordinate passes the strict vanishing test. [Padded Gram, marking and scale](REDUCED_RITZ_SOURCE_TRANSFER.md#the-logarithmic-degree-search)

Using just those rows recovers precisely \(C\), since the marking preserves the two blocks. The automatic all-row test returns a sublattice of \(C\) containing its whole capped ball. It may shrink \(C\) further on a multitrack source. If the cheap part has ring rank one, invariance and the surviving nonzero incumbent force equality. Removing the padding is a public preprocessing step; exact shortest search on the remaining cheap block still depends on that block.
