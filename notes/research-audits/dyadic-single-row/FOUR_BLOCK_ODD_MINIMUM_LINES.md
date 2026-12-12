# The two minimum-bearing lines of the four-block lift at odd minimum

Alexander Kolpakov

Let \(n\ge4\) be a power of two, \(Z=\zeta_{2n}\), \(R=\mathbb Z[Z]\), and \(K=\mathbb Q(Z)\). Let \(I\) be a fractional \(R\)-ideal with \(I\bar I=R\), equipped with the canonical squared norm \(q_0(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n\). Write \(z=\zeta_{8n}\), \(z^4=Z\), and \(S=R[z]\).

**Theorem.** If the squared minimum \(\mu\) of \(I\) is odd, every shortest vector in the four-block even unimodular lift is a doubled source minimizer in a single physical block, in either the \(IS\) or the \(\bar I S\) lane. The two coordinate lines over \(\mathbb Q(z)\) are exactly the lines bearing a minimum. Their intersections with the target are \(2IS\) and \(2\bar I S\), respectively. Their ideal classes are inverse and can be distinct even though the target module is free. [Four-block construction and equality cases](../../FOUR_BLOCK_EVEN_UNIMODULAR_ORACLE.md#why-four-blocks-suffice)

**Parity at two.** The normalized trace pairing has orthonormal power basis, so \(I\bar I=R\) makes the underlying Euclidean lattice integral and self-dual for the coefficient inner product; the ideal itself may be fractional. The unique prime \(\pi=1-Z\) over two is conjugation invariant. The ideal equation gives \(v_\pi(I)=0\), so the power coefficients \(a_j\) of \(a\in I\) are 2-adic integers. Consequently
\[
q_0(a)=\sum_j a_j^2\equiv\sum_j a_j\equiv a\pmod\pi
\]
in the common residue field \(\mathbb F_2\). Every source minimizer in either lane therefore has valuation zero.

**Eliminating mixed equality cases.** Use the local identity between \(I\) and \(\bar I\) in the four-block congruence \(y=f x\pmod 2\). In \(R/2R=\mathbb F_2[\pi]/(\pi^n)\), put \(Z=1+\pi\). Up to a common lower-ring unit the four coefficients of \(f\) on \(1,z,z^2,z^3\) are
\[
 A=Z^{-2},\quad B=Z^{-2}(1+Z),\quad
 C=Z^{-2}(1+Z)^2,\quad D=Z^{-3}(1+Z^3).
\]
The graph has squared minimum \(2\mu\). Its deep equality case requires one occupied block in each lane, each equal to \(1+i\) times a minimizer, with \(i=Z^{n/2}\). The input block has valuation exactly \(n/2\). The coefficients \(A\) and \(B\) produce nonzero entries at distinct output positions, since their valuations are zero and one and \(n/2+1<n\). This contradicts the single occupied output block.

The shallow equality case requires four occupied blocks in total, all source minimizers. They all survive reduction modulo \(\pi\). Since \(f\bmod\pi\) acts as the identity on the four positions, the two lanes must have the same two occupied positions. Rotate the input and output together. For positions \(0,1\) or \(0,2\), the matrices from those input positions to the two *unoccupied* output positions, dropping the common unit, are respectively
\[
 \begin{pmatrix}C&B\\ D&C\end{pmatrix},
 \qquad
 \begin{pmatrix}B&ZD\\ D&B\end{pmatrix}.
\]
The factor \(Z\) is the wrap \(z^4=Z\). The first determinant \(C^2+BD\) has valuation two, since \(BD\) has valuation two and \(C^2\) is divisible by \(\pi^4\). For the second,
\[
 Z^5(B^2+ZD^2)= Z+Z^3+1+Z^6=\pi^3+\pi^4+\pi^6.
\]
Thus the second determinant has valuation three. Both determinants are nonzero modulo \(\pi^n\). Multiplication of either zero-output equation by its adjugate would annihilate a unit input coordinate by this nonzero determinant. This excludes shallow equality as well.

Only the zero-residue equality case remains. Every doubled shortest block occurs in its lane, and the graph congruence, with \(f\) invertible modulo two, gives exactly \(2IS\) or \(2\bar I S\) on intersection with that lane. The argument uses the odd canonical source minimum to determine the block valuations.

**A free target with no principal minimum-bearing line.** Take \(n=32\), \(\mathfrak p=(193,Z-94)\), and \(I=\mathfrak p/\bar{\mathfrak p}\), where \(\bar{\mathfrak p}=(193,Z-154)\). This source has squared minimum three and ordinary ideal class of order seventeen. Its four-block target has squared minimum six. Extension to \(S\) preserves the order of this class, since \(N_{\mathbb Q(z)/K}(IS)=I^4\) and four is coprime to seventeen. The two saturated minimum-bearing lines consequently represent distinct nonprincipal classes of order seventeen. The four-block decoder still reads a source shortest vector from any target shortest vector. [Ideal, minimum and ordinary class certificate](../../WITTPIC_ALLOCATION.md) · [Explicit minimum vector](../../SHORT_GALOIS_CLASS_RELATIONS.md)
