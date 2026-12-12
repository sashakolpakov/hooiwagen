# One normalized parity bit at a genuine half-lattice center

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\) dyadic. For a coefficient graph
\[
 L=\{(u,v)\in R^2:v\equiv Hu\bmod QR\}
\]
and a half-center \(t\in\tfrac12 L\setminus L\), draw \(w=(u,v)\) **on the full lattice** with probability proportional to \(2^{-\|w-t\|^2}\), including \(w=0\). Let \(p=\Pr[u(1)=1\bmod2]\). The isometry \(w\mapsto2t-w\) forces \(p=1/2\) if the first lane of \(2t\) has odd coefficient sum.

**Theorem.** In the complementary case where the reflection preserves the bit, distinguishing \(p<1/100\) from \(p>99/100\) is NP-hard by a deterministic, single-query polynomial-time reduction. The query uses the fixed public center \(c_0=(0,Q/2)\), half the canonical second graph basis vector. The modulus is a power of two of polynomial numerical size and \(H\equiv1\bmod4R\). The homogeneous first shell can also be supplied. Therefore a generic half-centered sampler with constant total-variation error below \(1/4\), or a generic estimator for this bit to additive \(1/4\), would put NP in the corresponding bounded-error complexity class after a constant number of repetitions. This uses a shifted full Gaussian; the centered problem conditioned on a nonzero word is a different normalized distribution. [Centered parity formulation](GLOBAL_THETA_PARITY_BIT.md) · [Ordinary shifted Gaussian sampling and CVP](https://arxiv.org/abs/1506.07490)

## An integer energy gap for the parity of an optimum

Given a simple graph \(E\) and Independent Set threshold \(1\le k\le |V|\), replace each vertex by two nonadjacent twins, with all four edges between twin pairs of adjacent vertices. Join the resulting graph to an independent set of \(2k-1\) new vertices, including every edge across the join. The new graph \(J\), of \(m\) vertices, has independence number
\[
 a=\max\{2\alpha(E),\,2k-1\}.
\]
Thus \(a\) is even exactly on YES inputs. Independent Set is NP-complete by complementation of Clique. [Karp, *Reducibility Among Combinatorial Problems*](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf)

Assign its vertices sites \(j_i=i+2m i^2\) for \(0\le i<m\), and choose the least dyadic \(n>4j_{m-1}+4\). Positive pairwise differences are distinct: reduction modulo \(2m\) recovers \(i-i'\) for \(i>i'\); subtracting this integer from the difference and dividing by \(2m(i-i')\) recovers \(i+i'\). No positive difference wraps to a negative one at the chosen degree. Let \(P\) be the negacyclic shift, \(s=\sum_i X^{j_i}\), \(d=20(m^2+1)\), \(r=2|E(J)|\), and set
\[
 B=dI+\sum_{\{i,j\}\in E(J),\,i>j}
           (P^{j_i-j_j}+P^{-(j_i-j_j)}).
\]
Its diagonal is \(d\), its off-diagonal absolute row sum is at most \(r<d/20\), and each off-diagonal entry between selected sites is exactly the corresponding adjacency bit. Every eigenvalue belongs to \([d-r,d+r]\).

For integer coefficient vectors \(x\), consider \(f(x)=x^\mathsf TBx-(d+1)\langle s,x\rangle\). At a minimizer, comparison with \(x\pm e_i\) gives \(|2(Bx)_i-(d+1)s_i|\le d\). At a largest coordinate in absolute value this gives \(\|x\|_\infty\le(2d+1)/[2(d-r)]<2\). A nonzero off-site then has \(|(Bx)_i|\ge d-r>d/2\), impossible. At a selected site a negative coordinate gives \((Bx)_i\le-d+r\), whereas the test requires \((Bx)_i\ge1/2\). Consequently \(x=\mathbf1_U\) for a subset of sites. Its energy is \(-|U|+2|E(J[U])|\). Deleting an endpoint of an occupied edge strictly decreases this expression. The minimizers are exactly the maximum independent sets, their common energy is \(-a\), and every integer vector of the other coefficient-sum parity has energy at least \(-a+1\), since \(f\) is integer-valued.

## Reciprocal tag and uniform computation of the square root

Work in \(R_\mathbb R=R\otimes_\mathbb Z\mathbb R\) with the Euclidean coefficient metric. Since \(B\) is multiplication by a real self-adjoint ring element, its positive square root is multiplication by a self-adjoint \(g\) in this algebra. Put \(\tau=(d+1)g^{-1}s/2\). Thus for a signed scalar \(a_0=\pm1\),
\[
 \|gx-\tau a_0\|^2=\|\tau\|^2+f(a_0x).
\]
Choose \(\ell\) to be the least dyadic integer at least \(100d(m+1)\), and put \(K=\ell^2/2\), \(u_0=\|g^{-1}\|^2\), \(E_0=K^2u_0\). At the source center \((0,1/2)\) use the matrix
\[
 A=\begin{pmatrix}g&-2\tau\\0&2K/g\end{pmatrix}.
\]
Its squared cost on the translated parameter \((x,y-1/2)\) is
\[
 F(x,y)=\|gx-\tau b\|^2+\|K b/g\|^2,\qquad b=2y-1\equiv1\bmod 2R .
\]
The only admissible signed monomials \(b\) are \(+1,-1\), at \(y=1,0\) respectively. Every other \(b\) has squared norm at least two. We have \(1/(d+r)\le u_0\le1/(d-r)\) and \(\|\tau\|^2\le V=(d+1)^2m/[4(d-r)]\). Write \(U=3+K^2/(d-r)+V\), a polynomial numerical bound. The nonmonomial tag cost is at least \(2K^2/(d+r)>U+1\): the difference \(2/(d+r)-1/(d-r)=(d-3r)/(d^2-r^2)>0.8/d\), and \(0.8K^2/d>4+V\) by the chosen \(\ell\). The affine minimum is \(e=E_0+\|\tau\|^2-a\le U-3\), both tags attain it, and every word with the wrong parity of \(x(1)\) costs at least \(e+1\). The comparison uses integer differences on the two signed tags and the global bound on all other tags.

All real coefficients in this construction admit uniform polynomial-bit approximations. In coefficient \(\ell_1\) norm put \(Z=(B-dI)/d\), identifying the matrix with its multiplier; then \(\|Z\|_1\le r/d<1/20\). The binomial series for \(g=\sqrt d(1+Z)^{1/2}\) and \(g^{-1}=d^{-1/2}(1+Z)^{-1/2}\) converge in this norm. The absolute binomial coefficients are at most one, so after degree \(p\) the relative-to-scalar \(\ell_1\) tail is at most \((20/19)20^{-(p+1)}\). Compute \(\sqrt d\) and its inverse by rational bisection. Thus \(b_0\) bits of absolute coefficient accuracy cost polynomial time in \(m,b_0\), including the polynomial-bit rational arithmetic in the truncated convolution products. The norm bounds on \(g^{\pm1},\tau\) and all products used below are polynomial in \(m\).

## A half-center in one written graph

The normalized matrix \(A/\ell\) has determinant one at every embedding, by \(2K=\ell^2\). It is the product of \(\operatorname{diag}(g/\ell,\ell/g)\) and the upper shear with entry \(-2\tau/g\). Factor that diagonal using the elementary upper and lower shears for a determinant-one diagonal pair. Write \(L(1)\) for the final lower unit shear with entry one. Factor \(L(-1)A/\ell\) into alternating upper and lower elementary shears, padding by identity shears to start upper and end lower. The number \(h\) is even and bounded by an absolute constant. The factors and inverses all have polynomial numerical coefficient norms.

Round the off-diagonal entries to a common grid \(2^{-b_0}R\), prescribing each numerator to be \(1\bmod 4R\) in the full coefficient ring. Approximation with certified error below a quarter grid unit allows this rounding with per-coefficient error at most three grid units, using the nearest allowed residue for each coefficient. Multiply the rounded factors on the left by \(L(1)\), obtaining \(\widehat A\). Put
\[
 M=2^{b_0h}\widehat A,\qquad Q=2^{2b_0h},\qquad
 \lambda=Q/\ell^2,\qquad D=2n .
\]
Choose \(b_0\) large enough that \(\|(\widehat A-A/\ell)(A/\ell)^{-1}\|_{\rm op}\le1/[1000(U+1)]\) and \(\lambda\ge10^4(D+1)\log_2(10+\lambda(U+2))\). The first condition follows from the explicit telescoping bound \(n^{O(1)}2^{-b_0}\), using the preceding factor norms. The second can use the ceiling of the binary logarithm. Both hold at \(b_0=O(\log n)\); thus \(Q,\lambda U\) are polynomial numerically. The same approximation bounds hold on every real input, including the translated parameters.

Take \(b_0\ge2\). Each cleared upper factor is \(E_{12}\bmod4R\), and each lower one \(E_{21}\), where \(E_{ij}\) are matrix units. Their even alternating product is \(E_{11}\). The final left shear gives \(M\bmod4R=\left(\begin{smallmatrix}1&0\\1&0\end{smallmatrix}\right)\). The top-left entry is a unit modulo \(Q\); solve for \(H\) from the first column. The relation holds on the second column by \(\det M=Q\). Both the column module and the graph have index \(Q^n\), giving equality and \(H\equiv1\bmod4R\). This is the usual two-track compiler with a prescribed ending parity. [Graph rounding and index](REDUCTION.md#approximating-a-determinant-one-matrix-by-a-single-dyadic-check)

Prescribe \(t=M(0,1)/2\). It has integral physical coefficients since the second column of \(M\) vanishes modulo \(2R\), while \(t\notin L\) since \(M\) is a free basis. On each \(w=M(x,y)\) its first physical lane satisfies \(w_1\equiv x\bmod2R\). In particular \((2t)_1\equiv0\bmod2R\). Thus reflection interchanges the paired minimum witnesses without changing their bit. On this family the bit is measured on the lattice sample \(w\).

**The public center.** Write the entries of \(M\) as \(\left(\begin{smallmatrix}P&A_1\\R_1&S_1\end{smallmatrix}\right)\). Fix any integral representative of the written slope \(H\). By graph membership, \(R_1-HP=Qk_1\) and \(S_1-HA_1=Qk_2\) for \(k_1,k_2\in R\). Since \(\det M=Q\), cancellation of the nonzero integer \(Q\) gives
\[
                  Pk_2=1+A_1k_1.
\]
Here \(P\equiv1,\ A_1\equiv0\bmod4R\), so \(k_2\equiv1\bmod4R\). In particular
\[
 b=t-c_0=(A_1/2,(S_1-Q)/2)\in L,\qquad c_0=(0,Q/2).
\]
Indeed both entries are integral and the output residual is \(Q(k_2-1)/2\in QR\). Its first lane \(A_1/2\) belongs to \(2R\). Translation \(w\mapsto w-b\) is therefore a bijection on \(L\) preserving the measured bit and carrying the law centered at \(t\) exactly to the law centered at \(c_0\). This public center is outside \(L\) and its double is \((0,Q)\in L\), independently of the slope and the graph instance. All ensuing bounds proved at \(t\) apply at \(c_0\) without changing the bit.

## Probability gap and the ordinary minimum

A correct-bit word from an affine source minimizer has physical cost at most \(\lambda(e+1/32)\), and all wrong-bit words have cost at least \(\lambda(e+31/32)\). These follow from the multiplicative squared bounds \((1\pm1/[1000(U+1)])^2\) at \(e,e+1\) and monotonicity for larger energies; actual compilation may split ties among words with the correct bit.

The distances to \(t\) can be quarter-integers. For integer \(j=\|2(w-t)\|^2\), at most \((2\sqrt j+1)^D\) lattice words have that grade, since \(2(w-t)\in\mathbb Z^D\) and the map is injective. For \(J\ge8D\),
\[
 \sum_{j\ge J}(2\sqrt j+1)^D 2^{-j/4}
 \ \le\ 16(3\sqrt{J+1})^D\,2^{-J/4}.
\]
Indeed \(2\sqrt{J+i}+1\le 3\sqrt{J+1}\exp(i/[2(J+1)])\), and the series ratio is at most \(e^{1/16}/2^{1/4}<0.90\). Put \(J=\lceil4\lambda(e+31/32)\rceil\). It exceeds \(8D\), and \(J+1\le 4\lambda(U+2)+2\). The scale choice bounds the logarithm base two of the prefactor by \(\lambda/32\). Dividing this tail by the weight of the one correct word gives an error probability at most \(2^{-29\lambda/32}<1/100\). Thus even \(a\) gives \(p<1/100\), odd \(a\) gives \(p>99/100\), deciding the original threshold in one parity query.

At the ordinary center zero the unscaled homogeneous metric instead has zero-tag words of costs \(x^\mathsf TBx\). Exactly the signed monomials attain \(d\): all other nonzero \(x\) cost at least \(2(d-r)>d\). At \(y\ne0\) the second lane alone costs at least \(4K^2/(d+r)>2d\). These multiplicative gaps survive the same rounding. All \(2n\) signed rotations of \(M(1,0)\) tie by \(R\)-linearity, giving the exact homogeneous first shell for every output. Their description in the compiled basis and their unrounded energy at fixed \(m\) are independent of the graph edges. The physical matrix and the rounded numerical grade may depend on the instance.

**Alternative check from the fixed-trinomial source.** Start with the rounded target \(T'\) from triangular-grid Independent Set on the ideal of \(g=32+X+X^L\). The preimages of every closest vector are indicators of maximum independent sets. If \(T'\) has common denominator \(d_T=O(n^2)\), each squared affine cost lies in \(d_T^{-2}\mathbb Z\); hence a word of the wrong coefficient-sum parity has gap at least \(d_T^{-2}\). Using the same reciprocal tag and genuine half-center with inverse-polynomially smaller matrix error and \(\lambda\) larger by a sufficiently large polynomial factor concentrates the parity on \(\alpha(S)\bmod2\), still with polynomial numerical modulus. Deleting vertices successively leaves induced triangular grid subgraphs, and each deletion changes the independence number by zero or one, determined by the two consecutive parities. This gives a separate polynomial Turing reduction; the signed-lag construction above gives a many-one reduction. [Fixed-trinomial source](../../../manuscripts/dyadic-decoding/three-shifts.tex) · [Reciprocal tags and precision bounds](HOMOGENEOUS_ANNULUS_THETA_HARDNESS.md)

For any nontrivial half-center, nearest points occur in distinct reflected pairs. In particular \(\operatorname{dist}(t,L)\ge\lambda_1(L)/2\), outside the \(0.49\) smallest-normalized-determinant unique-decoding guarantee in Theorem B(c). Its approximate-distance conclusion gives no exact decision across the affine unit gap above. A generic informative-bit supplier or generic narrow half-shifted sample would give the stated complexity consequence. This does not give a hardness result for the centered punctured SVP bit or the homogeneous first minimum. [Theorem B(c)–(d) statements](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean)
