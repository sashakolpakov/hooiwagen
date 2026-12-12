# Searching a price progression with one auxiliary graph coordinate

Alexander Kolpakov

Let \(L\) have ordinary dimension \(D\), rational positive Gram \(G\), squared minimum \(\mu\), and \(g=(\det G_L)^{1/D}\). Let \(Q=G+v^{\mathsf T}v\) have a supplied obtuse superbase on the same lattice. For a positive rational spacing \(\Delta\), put \(\widehat L=L\oplus\mathbb Z\) and
\[
                   H[x,k]=G[x]+(vx-\Delta k)^2 .
\]
A graph superbase of \(H\) allows an infinite price progression to be optimized in polynomial bit time. One closest-point call decides whether a suitable superbase exists among all integral shears extending a fixed rooted basis for \(Q\). A separate spacing bound applies to **every** graph superbase of \(H\). [Rank-one graph majorant on every input](UNIVERSAL_RANK_ONE_GRAPH_MAJORANT.md) · [Original-lattice period batches](GRAPH_PRICE_PERIOD_BATCHES.md)

## Testing every shear in the rooted basis

Use the basis obtained by omitting one superbase vertex for \(Q\). The matrix has nonpositive off-diagonals and \(p=Q\mathbf1\ge0\). For \(w\in L\), write \((x,k)=(z+kw,k)\). The matrix in these coordinates is
\[
  \begin{pmatrix}Q&-c\\-c^{\mathsf T}&e\end{pmatrix},\qquad
  c=\Delta v^{\mathsf T}-Qw,\qquad e=Q[w]-2\Delta vw+\Delta^2 .
\]
The basis and its negative sum form an obtuse superbase exactly when
\[
                    0\le c\le p,\qquad \mathbf1^{\mathsf T}c\le e.       \tag{1}
\]
Compute **any** \(Q\)-closest word \(w\) to \(\Delta Q^{-1}v^{\mathsf T}-\mathbf1/2\), then test (1). Indeed if \(w_0\) satisfies the first box and \(d\in\mathbb Z^D\), then
\[
 2(c_0-p/2)^{\mathsf T}d
 \le\sum_i p_i |d_i|\le Q[d]
 =\sum_i p_i d_i^2+\sum_{i<j}(-Q_{ij})(d_i-d_j)^2.
\]
Thus \(w_0\) is closest. For another closest \(w=w_0+d\), both inequalities are equalities. The entries \(d_i\) are constant on each component of the positive internal edges. Each component has positive total ground capacity by positive definiteness. A nonzero constant must be \(1\) with \(c_{0,i}=p_i\) throughout, or \(-1\) with \(c_{0,i}=0\) throughout. At zero-capacity sites the endpoint values agree. Shifting that component swaps its box endpoints and preserves the first test. The last slack \(e-\mathbf1^{\mathsf T}c\) equals the closest-point objective plus a constant independent of \(w\). Every tie therefore gives the same decision. The graph CVP and the exact tests cost polynomial bit time, including rejection. One may try every omitted vertex and both signs of the auxiliary generator. Failure excludes the tested extensions of the supplied superbase; a different superbase for \(H\) can also be used in the algorithms below. [Graph CVP and bit costs](../../MIDPOINT_FACET_SEARCH.md)

Every original chart has at least one admissible spacing of polynomial bit length. For nonzero \(v\), compute the least \(\eta>0\) with \(w=\eta Q^{-1}v^{\mathsf T}\in L\) by clearing denominators and taking a coordinate gcd. At \(\Delta=\eta\) one has \(c=0\) and \(e=\eta^2/(1+vG^{-1}v^{\mathsf T})>0\), giving a direct product in the sheared basis. One may test smaller spacings such as \(\eta/2^j\) for any polynomial number of polynomially bounded nonnegative integers \(j\), charging each unsuccessful CVP. The same-lattice majorant construction thus supplies an unconditional graph progression, although the determinant bound below can force its numerical spacing to be large. When \(v=0\), the raw basis already gives a product for any spacing.

## Excluding all physically zero responses

For rational \(r\), the target \((0,-r/\Delta)\) gives the progression objective
\[
           \min_{0\ne x\in L,\,k\in\mathbb Z} G[x]+(vx-r-\Delta k)^2 .
\]
First compute an ordinary \(H\)-closest word. If it projects to \(x\ne0\), it solves the query. Otherwise it is a word \(z_0\) on the primitive pure axis \(\mathbb Za\), \(a=(0,1)\). Some closest feasible word is \(z_0+r_S\) for one proper signed superbase sum \(r_S\notin\mathbb Za\). To see this, express any feasible difference from \(z_0\) by its nested levels. At least one is nonvertical. Closestness makes the objective increment of each single level nonnegative, and all cross inner products between the levels are nonnegative. Keeping just the nonvertical level cannot increase the objective.

Use rooted integral coordinates and test both signs of a nonempty binary indicator. Every such sum is primitive, so the only forbidden nonzero words are \(a,-a\); for each sign at most one nonempty binary pattern gives one of them. The objective on the indicators is a cut plus linear vertex terms. Pin a bit on for nonemptiness and, when a forbidden pattern exists, some bit to differ from it. Minimizing over the pin choices costs \(O((D+1)^2)\) min-cut calls. This excludes all physical-zero words without listing the auxiliary integers. At an offset congruent to a winning price, every minimizing response reprices to a physical minimum. At an arbitrary offset a nearest auxiliary integer incurs penalty at most \(\Delta^2/4\), also sufficient for exact extraction when this is strictly smaller than the physical grade spacing.

## Recovering a source graph minorant from the pure cut

Orthogonal projection off \(a\) induces exactly \(G\) on \(\widehat L/\mathbb Za=L\), since the auxiliary coordinate can be optimized over the reals. When \(\Delta^2<\mu\), the unique shortest pair of \(H\) is \(\pm a\). Its nested level decomposition consists of a single cut, since each nonzero level costs at least \(\Delta^2\). Thus \(a\) is a cut up to sign in **any** supplied graph superbase, a condition directly testable in rooted coordinates.

Whenever \(a\) is the cut of \(S\), remove the crossing edges of total weight \(\Delta^2\). Represent a word by an integral potential on all vertices, modulo addition of an independent integer constant on each of \(S,S^c\). This is exactly the integer quotient \(\widehat L/\mathbb Za\). Let \(B\) be the sum of the two internal graph energies. Computing \(G\) optimizes the relative offset between the cells over the reals. Beyond \(B\), what remains is the weighted variance of the crossing-edge differences, meaning the sum of their squared deviations from their weighted mean. Thus \(B\le G\). A nontrivial internal cut on one side, with zero potential on the other, has crossing differences of values zero and one, up to sign. Its additional energy in \(G\) is at most \(\Delta^2/4\).

If \(\Delta^2<\mu\), every nontrivial internal cut consequently has weight at least \(\mu-\Delta^2/4>0\). Both induced graphs are then connected, including the singleton case. Whenever they are connected, compute the smallest nontrivial internal cut weight \(\ell\). The product metric \(B\) on \(L\) has minimum \(\ell\) and a graph superbase obtained by identifying a ground vertex on each side. A one-side cut attaining \(\ell\) gives a physical incumbent costing at most \(\ell+\Delta^2/4\). Enumerate the whole \(B\)-ball through this value by graph cut layers and reprice in \(G\). This returns **all** source shortest words at cost \(D^{O(1+\Delta^2/\ell)}\operatorname{poly}(\text{bits})\), including failed candidates. When \(\Delta^2<\mu\) the exponent is bounded absolutely. The cut representation, connectivity and ratio are all input-checkable; the algorithm does not need \(\mu\) or the physical grade spacing.

## Retrieving a periodic band through the first energy scale

At rational cap \(b>0\), all words \(G[x]\le b\) with \(\operatorname{dist}(vx-r,\Delta\mathbb Z)\le\sqrt b\) can be returned in polynomial bit time whenever \(b\le2\mu\). If \(\Delta^2\ge b/8\), every requested \(x\) has a lifted point within squared distance \(2b\) of the progression target. A closest point and its translate of the centered \(H\)-ball through \(8b\) suffice by the triangle inequality. The lifted minimum is at least \(\min(\mu,\Delta^2)\ge b/8\), so the graph ball has polynomial size and enumeration cost. Deduplicate physical projections and verify both original inequalities. If \(\Delta^2<b/8\), use the pure cut and list the \(B\)-ball through \(b\). Here \(\ell\ge\mu-\Delta^2/4\), and one rounding per output tests its periodic price. At other budgets the second branch can fall back to the exact lifted ball scan if the pure cut or connectivity test fails.

Suppose a known \(R_b\) bounds the absolute price of some signed or marked rotation of a winner whenever \(\mu\le b\). Use a rational mesh of spacing between \(\sqrt b/2\) and \(\sqrt b\) in \([0,\min(R_b,\Delta/2)]\), covering the endpoint. Sign and period reduction put a winner into one of these bands at a successful threshold. Return the cheapest verified nonzero source word at a **completed** successful stage. The threshold must be at least \(\mu\), so coverage then ensures global optimality. Interleave all dyadic budgets from a rational lower bound on the squared minimum through a known incumbent, adding the incumbent as the final budget. The first completed successful stage costs, with polynomial time-sharing overhead, at most the time needed for the stage \(b\in[\mu,2\mu]\). This bounds the search by \(O(1+\min(R_b,\Delta/2)/\sqrt b)\) polynomial-time band calls, assuming \(R_b\) is also priced. In particular \(R_b=\sqrt{b\,vG^{-1}v^{\mathsf T}}\) always suffices. [Unperiodized bands and marked winning prices](HARMONIC_GRAPH_PRICE_SEARCH.md)

## A spacing bound for all graph superbases

For a graph metric of dimension \(t>0\) with minimum cut \(\lambda\), its Gram determinant to the power \(1/t\) is at least \(\lambda/2\). Every \(j\)-part partition crosses total weight at least \(j\lambda/2\), giving a fractional spanning-tree packing of mass at least \(\lambda/2\). Each rooted tree Laplacian has determinant one. Positive semidefinite domination and concavity of the log determinant give the bound. [Weighted spanning-tree packing](https://chekuri.cs.illinois.edu/papers/kcut-revisited-sidma.pdf#page=4)

For \(\Delta^2<\mu\), the quotient graph gives \(g\ge(\det B_L)^{1/D}\ge(\mu-\Delta^2/4)/2\), hence \(\mu/g<8/3\). For \(\Delta^2\ge\mu\), the lifted minimum is at least \(\mu\), and the lifted determinant is exactly \(\Delta^2\det G_L\). Applying the graph determinant bound in dimension \(D+1\) gives
\[
                  \frac{\Delta^2}{\mu}\ \ge\
                      \frac12\left(\frac{\mu}{2g}\right)^D .
\]
On high-minimum canonical unitary inputs with \(\mu/g\ge cD\), every lifted superbase therefore requires large spacing, regardless of its basis or its method of acquisition. A selected residue can still contain a winning price. The two-cell obstruction and its sharp boundary variance bound were derived independently in discussion with Interlocutor and the primary analysis.
