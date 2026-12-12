# Exponentially many feasible labels in every half-dimensional projection

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\) for a dyadic \(n\), and put \(Q=n^2\). Choose \(H\) uniformly above \(H_0=1+2X\bmod 4R\) in \(R/QR\). Equip
\[
 L=\{(x,y)\in R^2:y=Hx\bmod QR\}
\]
with the Euclidean coefficient metric in \(2n\) dimensions. Write \(\mu\) for its first nonzero squared length. With probability \(1-O(n^{-3/2})\), **on both sides of every rational orthogonal cut into two \(n\)-planes**, exponentially many distinct glue labels have a representative of squared arm cost less than \(0.77\mu\). The cuts may depend on the entire input or on a shortest word. The group on a side \(U\) is \((\operatorname{proj}_U L)/(L\cap U)\). Every label has an integral parent lift.

At the last empty integral grade \(\mu-1\), the same exponential lower bound applies for all sufficiently large \(n\). Each arm supplies a separate necessary energy test. If representatives in complementary arms have matching labels and total cost through \(\mu-1\), together they give the zero word.

## The minimum of the native graph

Put \(c=1/(\pi e)\). We prove \(\Pr[\mu\le c nQ]=O(n^{-3/2})\). A word through this cap with \(x\in QR\) must vanish for large \(n\). For every other word let \(d\) be the largest rational power of two dividing all the coefficients of \(x\). Then \(d\mid y\), and \(u=x/d,\ v=y/d,\ b=Q/d\) satisfy
\[
 u\notin2R,\qquad v=Hu\bmod bR,\qquad \|u\|^2+\|v\|^2\le U_b=cnb^2/Q.
\]
Any nonempty level has \(b\ge\sqrt{Q/(cn)}\), so eventually \(b>8\). Put \(\varpi=1-X\) and \(j=v_\varpi(u)<n\). For fixed \(u,v\) the probability of the check is zero unless \(v-H_0u\in4\varpi^jR\), and equals \((4/b)^n2^j\) otherwise. Indeed \(H-H_0\) is uniform on \(4R/bR\), multiplying by \(u\) has the same local image as multiplying by \(\varpi^j\), and \(bR\subseteq4\varpi^jR\). [Valuation calculation at smaller moduli](FOUR_LINES_AFTER_LIFT.md)

For \(b\le Q/32\) use the upper bound \((8/b)^n\) for a fixed pair. The Gaussian majorant with exponent \(n/U_b\) counts at most \(e^n(1+\sqrt{\pi U_b/n})^{2n}\) integer pairs. The expected number at this level is at most
\[
 \left[\frac{16e}{b}+16\pi e c\frac bQ\right]^n.
\]
The base is at most \(1/2+o(1)\) uniformly over the nonempty levels.

For \(b>Q/32\) count the possible pairs at valuation \(j\) in
\[
 L_j=\{(u,v):u\in\varpi^jR,\ v-H_0u\in4\varpi^jR\}.
\]
Its covolume is \(4^n2^{2j}\). It contains \(8\mathbb Z^{2n}\), so its covering radius is at most \(4\sqrt{2n}\). The Voronoi cells centered at the counted points are contained in the ball of radius \(\sqrt{U_b}+4\sqrt{2n}\). This enlargement multiplies volume by at most an absolute constant because \(Q=n^2,\ b>Q/32\), and \(2n\cdot4\sqrt{2n/U_b}=O(1)\). Multiply the volume bound divided by covolume by \((4/b)^n2^j\) and sum in \(j\). With \(V_{2n}=\pi^n/n!\), the expected number of reduced words at this level is at most
\[
 O(1)\frac{V_{2n}U_b^n}{b^n}
 =O(n^{-1/2})(\pi e c\, b/Q)^n .
\]
For \(b<Q\) here, \(b/Q\le1/2\). At \(b=Q\) each nonzero exception brings \(2n\) distinct signed rotations, because \(X\) has order \(2n\) in a field. Summing over levels and using this orbit size proves the claimed probability. The same use of symmetry in a first-moment bound occurs in the double-circulant packing literature. [Gaborit and Zémor](https://arxiv.org/abs/math/0605098)

## Two sphere packings count distinct labels

For a full Euclidean lattice \(L\), put \(\delta=\lambda_1(L^\#)^2\). Let \(U\) be a rational \(k\)-plane with \(\Lambda=\operatorname{proj}_U L\) and \(S=L\cap U\), both full lattices in \(U\). For \(0<B\le\mu\), let \(N\) count the distinct classes of \(\Lambda/S\) with a representative of squared length strictly below \(B\), including zero. With \(V_k\) the unit ball volume and \(\Delta_k\) the supremum of sphere-packing densities,
\[
 N\ \ge\ \left[\frac{V_k^{2/k}\sqrt{B\delta}}{4\,\Delta_k^{2/k}}\right]^k. \tag{1}
\]

First, \(\Lambda^\#=L^\#\cap U\) has shortest length at least \(\sqrt{\delta}\). Packing balls of radius \(\sqrt{\delta}/2\) about it gives \(\det(\Lambda^\#)\ge V_k(\sqrt{\delta}/2)^k/\Delta_k\), where determinants denote covolumes.

Next join distinct members of \(\Lambda/S\) when their difference has a representative of norm less than \(\sqrt B\). Every vertex has degree \(N-1\), so a greedy independent set contains at least \(|\Lambda/S|/N\) vertices. Lift those classes periodically in \(U\). Centers from different classes are separated by at least \(\sqrt B\). Centers in one class are separated by at least \(\lambda_1(S)\ge\sqrt\mu\). The resulting packing at radius \(\sqrt B/2\) gives \(N\ge V_k(\sqrt B/2)^k/(\Delta_k\det\Lambda)\). Use \(1/\det\Lambda=\det(\Lambda^\#)\) to obtain (1). Choosing \(S\) as the period counts the shared labels directly. [Earlier periodic packing count](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md)

In the systematic graph, the adjoint of multiplication by \(H\) is multiplication by \(\bar H\). Thus \(QL^\#=\{(s,t):s,t\in R,\ s+\bar Ht\in QR\}\). The integral isometry \((x,y)\mapsto(-\bar y,\bar x)\) carries \(L\) onto \(QL^\#\), giving \(\delta=\mu/Q^2\). Put \(k=n,\ B=\tau\mu\). Stirling gives \(V_n^{2/n}=(2\pi e+o(1))/n\). The Kabatiansky–Levenshtein bound gives \(\Delta_n\le2^{-0.598n}\) for sufficiently large \(n\). On the minimum event above, the base in (1) is at least
\[
 (1-o(1))\,2^{\,2(0.598)-1}\sqrt\tau.
\]
At \(\tau=0.77\) this exceeds one by a fixed amount. The event is independent of the choice of subspace. The same calculation works when \(k/n\) tends to any fixed positive ratio below \(2^{\,2(0.598)-1}\sqrt\tau\). [Cohn and Zhao, discussion of the packing exponent](https://arxiv.org/pdf/1212.5966#page=2)

## Consequence for carries

For any rational linear reading \(F:\mathbb R^{2n}\to\mathbb R^n\) of rank \(n\), including a scalar field-valued carry, take \(U=(\ker F)^\perp\). Its attained values \(F(L)\) are in bijection with \(\Lambda\). The minimum real energy in the affine fiber at \(t\) is \(\|(F|_U)^{-1}t\|^2\). Equation (1) lower-bounds the number surviving this test even when values differing by \(F(S)\) are pooled. Transporting the lattice and metric through Hadamard coordinates preserves the statement.

Any procedure that materializes the entire marginal list pays its output size before enforcing joint integral affordability. At total cap \(\mu-1\) full integral matching leaves only the zero word. The count leaves open an algorithm that chooses a winning label without constructing a marginal list. The probability statement alone does not certify the minimum of an individually supplied multiplier.

A further argument retains one common integral projection onto a larger plane while counting the original labels. Deterministic examples at the same modulus and low digits admit inexpensive joint carry and lift enumeration using the full multiplier. [Extra integral directions](EXTENDED_NATIVE_GRAPH_PROJECTIONS.md) · [Rational carry and lift search](RATIONAL_GRAPH_CARRY_ELLIPSOIDS.md)
