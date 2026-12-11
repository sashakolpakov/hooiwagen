# Large cuts in every coordinate order of a dyadic cyclic graph

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), \(\pi=1-\zeta_{2n}\), \(Q=2^a\) with \(a\ge1\), and \(R_Q=R/QR\). A slope \(H\in R_Q\) specifies the finite additive graph \(C_H=\{(x,Hx):x\in R_Q\}\) in two tracks of \(n\) power-basis coefficients. All logarithms below are base two. Across a coordinate cut \(U\), count states by \([C_H:C_H[U]+C_H[U^c]]\), where brackets denote the subgroup supported on the indicated sites. The same index is obtained on the full integral inverse image of the graph, since \(Q\mathbb Z^{2n}\) already splits across every coordinate cut.

Allow any linear ordering or binary tree of the \(2n\) sites, grouping sites into bags if desired. Each bag contains at most \(g\ge1\) **input** sites and may also contain output sites. Orders on the two tracks can differ. Let \(\mathcal S(n,a,L,g)\) consist of the slopes for which some such presentation has at most \(2^L\) states at every cut between bags of the order, or at every edge of the tree. Then
\[
 \log|\mathcal S(n,a,L,g)|
 \ \le\ \min\{na,\ 4n+4a+2ag+5\sqrt{naL}+\log(a+1)\}.                 \tag{1}
\]
The presentation may depend on the entire slope. The proof encodes a single short convolution relation. It pays for two subsets of the coordinate circle and does not encode an ordering or a tree.

## A cut gives an equation for the slope

Write \(A\) for the input sites and \(B\) for the output sites on the selected side. Use subscripts for submatrices of multiplication by \(H\). The two shortened groups have respective orders \(Q^{|A|}/|\operatorname{im}H_{B^c,A}|\) and \(Q^{n-|A|}/|\operatorname{im}H_{B,A^c}|\). They have trivial intersection. The state count is therefore
\[
       |\operatorname{im}H_{B^c,A}|\,|\operatorname{im}H_{B,A^c}|.          \tag{2}
\]
For nonzero \(H\), remove its common scalar coefficient content \(2^v\), putting \(H=2^v H_0\) with \(H_0\) uniquely determined modulo \(2^t,\ t=a-v\). Each image order in (2) is unchanged for \(H_0\) over this smaller ring. Reduction of the inputs is surjective, and multiplication by \(2^v\) embeds each reduced output group into the original one.

The quotient \(R_{2^t}\) is a principal local ring with maximal ideal \((\pi)\), residue field of order two, and length \(nt\), since \((2)=(\pi)^n\). Its element of valuation \(l<nt\) has multiplication kernel of cardinality \(2^l\) and image of index \(2^l\). At least one coefficient of \(H_0\) is odd, so \(v_\pi(H_0)<n\). The projection of its full image onto the \(B\) sites has index at most \(2^n\) there. If (2) is at most \(2^L\), the contribution to that projection from the \(A^c\) inputs has at most \(2^L\) possibilities, and the contribution from the \(A\) inputs has at most \(2^{t|A|}\). Thus
\[
                         t|B|\le t|A|+n+L.                              \tag{3}
\]
In particular no assumption of invertibility, paired sites or equal cut sizes is needed.

Put \(s=|A|>0\) and \(d=1+\lfloor L/s\rfloor\). The \(A\)-input kernel killed by the \(B^c\) outputs has index at most \(2^L\). If \(d\le t\), the subgroup of inputs on \(A\) divisible by \(2^d\) has index \(2^{ds}>2^L\). Consequently there is a kernel vector \(u\) with a coefficient indivisible by \(2^d\). Extending by zero produces the relation
\[
             u H_0=z\text{ in }R_{2^t},\qquad
             \operatorname{supp}u\subseteq A,\quad
             \operatorname{supp}z\subseteq B,\quad v_\pi(u)<nd.           \tag{4}
\]
For fixed \(u,z\) it has at most \(2^{nd}\) solutions by the kernel formula. Given the cut, an integer normal form supplies witnesses: lift its kernel to a full lattice of integer inputs on \(A\) and take any basis vector whose reduction has the required indivisible coefficient. All these cut tests and the modular computations have polynomial bit cost in \(n,a\) and the written cut. If \(d>t\), the unrestricted count \(2^{nt}\) is already at most \(2^{nL/s}\).

## Counting the slopes

Fix \(1\le j\le n/2\). For an order take the first bag prefix containing at least \(j\) inputs; it has fewer than \(j+g\). For a rooted binary tree descend to a minimal subtree with at least \(j\) inputs. An internal such subtree has fewer than \(2j\) inputs, and a leaf has at most \(g\). An unrooted tree of maximum degree three can be rooted by subdividing an edge. Thus for either type one can use
\[
                            j\le s\le 2j+g .
\]
The subtree defines a proper cut when there is more than one bag and the selected subtree is not the root. The root itself, or a terminal prefix equal to the whole order, has state count one and satisfies (2)–(4) as well.

For fixed \(t\) charge \(2^{2n}\) choices of the two subsets \(A,B\), and at most \(2^{t(s+|B|)}\) choices of the coefficients of \(u,z\). Equations (3) and (4) show that the logarithm of the count is at most
\[
                  4n+L+4tj+2tg+nL/j.                                   \tag{5}
\]
This also covers \(d>t\) by the unrestricted count above. Bound \(t\le a\), and charge at most \(a+1\) content choices including the zero slope. If \(0\le L\le na\), take \(j=\max(1,\lceil\sqrt{nL/a}/2\rceil)\). Then \(4aj\le 2\sqrt{naL}+4a\), \(nL/j\le2\sqrt{naL}\), and \(L\le\sqrt{naL}\), proving (1). For \(L>na\) use the unconditional count \(2^{na}\).

## A class-bearing shortest line forces a large cut

Fix \(A_0>0\) and \(\kappa\ge1\). Allow every \(2\le Q\le n^{A_0}\) of dyadic order, and any metric on each full integral graph lying between the cubic metric and \(\kappa\) times that metric up to a common scalar. Every shortest vector for any of these metrics lies within \(\sqrt\kappa\) times the cubic minimum length of its graph. Packing with half-minimum-radius balls gives at most \((1+2\sqrt\kappa)^{2n}\) such vectors per graph, simultaneously over all allowed metrics. Each vector specifies one \(K=\mathbb Q(\zeta_{2n})\)-line and thus one ideal class for the intersection of that line with the integral graph. Common Galois relabelings introduce at most \(n\) class conjugates. The graph, metric, word, tree and order can all depend on the target class. [Polynomial-modulus compiler and its class-packing argument](A_POLYNOMIAL_MODULUS_AND_ONE_CUBIC_OUTPUT_AT_THE_ORIGINAL_MINIMUM.md)

For example set
\[
       g\le\frac{n}{64(A_0+1)},\qquad L\le\frac{n\log n}{6400(A_0+1)} .
\]
In (1) the terms \(2ag\) and \(5\sqrt{naL}\) contribute at most \((1/32+1/16)n\log n\). The remaining terms, the number of modulus trials, packing and conjugacies contribute \(O_{A_0,\kappa}(n)\) bits. The canonical unitary ideal classes have cardinality at least \(2^{(n/4)\log n-O(n)}\); representatives of polynomial bit height exist, and all but an exponentially small fraction also have linear squared minimum in their original unimodular metric. The fraction of classes reachable by a shortest line under the displayed cut and bag bounds is therefore at most \(2^{-(5/32)n\log n+O_{A_0,\kappa}(n)}\). For almost every such class any successful polynomial-modulus graph has a bag with \(\Omega_{A_0}(n)\) input sites or a cut requiring \(\Omega_{A_0}(n\log n)\) bits to label all its states. This includes the weaker success requirement that just one shortest line carries the class. [Canonical class count and representative heights](../../IDEAL_CLASS_MINIMUM.md)

The proof counts full graph states on coefficient sites. A cost-dependent procedure can impose additional restrictions before storing states or select them through other arithmetic. Earlier results compute the width for a consecutive one-track ideal presentation, characterize pairwise minimum cuts using cyclic symmetry, and bound exact lattice-tree width from the normalized minimum. The convolution relation (4) and the count over arbitrary two-track coordinate trees also apply when the ambient graph itself has small normalized minimum. [Consecutive power-basis states](POWER_BASIS_TRELLIS_WIDTH_AND_PRIME_LABEL_SEARCH.md) · [Cyclic cuts](CYCLIC_MINIMUM_CUTS_AND_FLAT_PRIME_CHARTS.md) · [Determinant and cut width](DETERMINANT_BOUNDS_FOR_ORTHOGONAL_TRELLISES_AND_PACKET_NEIGHBORS.md)
