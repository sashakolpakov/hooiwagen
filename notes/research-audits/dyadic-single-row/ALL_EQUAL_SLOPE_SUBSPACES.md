# Recovering every marked subspace of minimum normalized determinant

Alexander Kolpakov

Let \(L=\mathbb Z^D\) carry a positive rational Gram matrix \(G\) and an integral isometry \(J\) with \(J^n=-I\), where \(n\) is a power of two and \(D=rn\). Set \(K=\mathbb Q[J]\). For a rational subspace \(U\) put \(L_U=L\cap U\), and let \(c(U)\) be its covolume in the induced metric. Use \(c(0)=1\).

**Theorem.** From \(G,J\) one can find all nonzero \(K\)-subspaces attaining the least value of \(c(U)^{1/\dim_{\mathbb Q} U}\). There are at most \(2^r-1\). The algorithm returns a saturated integral basis for each and takes zero-error expected quantum time \((2n)^{O_r(\log(2n))}\operatorname{poly}(\beta)\) for fixed \(r\), where \(\beta\) is the input bit length. It works on projective modules of any ideal class. Its objective is normalized determinant. An arbitrary shortest vector need not span a minimizing subspace.

The canonical Harder–Narasimhan filtration gives the largest minimizing subspace among all ordinary rational subspaces. It is \(J\)-invariant by uniqueness, hence is a \(K\)-space and contains every marked minimizer. Restrict to that saturated first term, retaining its induced form and marking. It is semistable, so a nonzero subspace qualifies exactly when its slope equals the ambient slope. Write \(D,r,L,G\) for the restricted instance. The algorithm below uses only this published filtration operation and exact rational linear algebra. [Canonical filtration and its bit bounds](HN_DECODING_INDEX.md#an-index-theorem)

## Why the equality projectors commute

For two equality subspaces \(U,V\), let \(H=U\cap V\), \(S=U+V\). Passing to the saturated lattice in \(S\), then computing the volume of \(L_U+L_V\) by projection, gives
\[
 c(S)c(H)\le c(U)c(V).
\]
The ratio of the right-hand side to the left is the index \([L_S:L_U+L_V]\) divided by the product of the sines of the noncommon principal angles. This follows by choosing a basis of \(L_H\), extending it separately in \(L_U,L_V\), and projecting the remaining columns off \(H\). Semistability and \(\dim U+\dim V=\dim H+\dim S\) force equality throughout. Thus \(S,H\) attain equality (with the convention at zero), the index is one, and \(U\ominus H\) is orthogonal to \(V\ominus H\). The rational orthogonal projectors \(P_U,P_V\) therefore commute. Each also commutes with \(J\). Any set of these projectors splits the ambient space into joint nonzero orthogonal eigenspaces, or blocks. There are at most \(r\) such blocks, since each has positive \(K\)-dimension. The full set of equality projectors is simultaneously diagonalizable and each equality space is a union of its blocks. A block by itself need not be an equality space.

## Exposing a missing subspace

Start with the single ambient block. At any stage the blocks are given by mutually commuting equality projectors already recovered. Enumerate their unions and keep those attaining original equality, using saturation and exact determinant powers. For each block \(C\), compute a rational basis for the space of symmetric matrices \(A\) satisfying
\[
 J^TAJ=A,\qquad P_C^TA P_C=A,\qquad \operatorname{tr}(G^{-1}A)=0.
\]
Clear the denominators of each basis matrix. For a saturated basis matrix \(X\) of \(U\) of ordinary dimension \(h\), write \(G_U=X^TGX,\ A_U=X^TAX\). For the perturbation \(G+tA\), the derivative of \(h^{-1}\log\det(G_U+tA_U)\) at zero is
\(\theta_U=\operatorname{tr}(G_U^{-1}A_U)/h=\operatorname{tr}(P_U G^{-1}A)/h\).
All unions of current blocks have zero derivative, including the ambient space.

Any hidden equality space \(U\) which is not a block union splits some block \(C\), with \(0<b=\dim(U\cap C)<c=\dim C\). The rational form
\[
                 A_*=G(P_U P_C-(b/c)P_C)
\]
belongs to the displayed test space and has \(\operatorname{tr}(P_U G^{-1}A_*)=b-b^2/c>0\). Some computed basis form therefore gives a nonzero derivative on \(U\). Use both signs of its perturbation. For one sign, the first-order decrease places \(U\) strictly below all current unions. The following bounds ensure that this separation holds simultaneously in all dimensions and that the new smallest slope can only come from the old equality spaces.

Scale the original \(G\) to be integral and set \(\Delta=\det G\ge1\). If the original slope \(h^{-1}\log\det G_U\) is strictly above \(D^{-1}\log\Delta\), then \((\det G_U)^D\ge\Delta^h+1\). The log slope gap is at least \(1/(2D^2\Delta^D)\). For an equality space \(\det G_U=\Delta^{h/D}\le\Delta\), so a nonzero derivative for integral \(A\) has magnitude at least \(1/(D\Delta)\). For each test form take an integer
\[
 M\ge \max(1,\|G^{-1/2}AG^{-1/2}\|_2),\qquad
 t=\frac{1}{100D^2\Delta^D(1+M)^2}.
\]
One may round \(1+D^2\max_{ij}|(G^{-1})_{ij}|\max_{ij}|A_{ij}|\) upward for \(M\). Every metric compression has relative eigenvalues of absolute value at most \(M\). Both perturbed Grams are positive and on every \(U\) the normalized log-slope change has absolute value at most \(2tM\); its difference from \(\pm t\theta_U\) has absolute value at most \(t^2M^2\), by the scalar logarithm bound. In particular \(4tM<1/(2D^2\Delta^D)\) and \(2t^2M^2<t/(D\Delta)\). Old strictly larger slopes stay above the new ambient slope. When \(U\) splits a block, some trial makes an old equality space strictly cheaper than every current union, including the whole lattice. These comparisons allow competitors of every ordinary dimension.

Run canonical filtration on each \(G\pm tA,J\). Take its saturated first term, check original equality, and refine the blocks whenever the returned projector splits one. Such a refinement must occur while any equality subspace is not yet a block union. Restart the trials after every refinement. After at most \(r-1\) refinements, or after exhausting a complete pass without one, the original determinant tests on the at most \(2^r\) final unions give the complete output.

## Written cost

There are \(O(r^2D^2)\) filtration calls. A compact saturated basis can be recovered after each call by normal form. For an original equality, Cauchy–Binet gives
\[
 \max_I |\det X_I|^2\le\det(X^TX)\le
 \Delta\,\max(1,\|G^{-1}\|_2)^D .
\]
The same estimate covers the initial largest minimizing term before restriction since its normalized determinant is at most that of the original ambient lattice. These bounds give rational echelon representatives and saturated Hermite bases with polynomial bit length by pivot minors. For each returned equality,
\(P_U=X(X^TGX)^{-1}X^TG\) has polynomial bit length. A block projector is a product of at most \(r-1\) such projectors or their complements. Computing the linear test spaces, clearing denominators, choosing \(M,t\) and clearing the perturbed Gram denominator all use polynomial bit length. The determinant and linear-system caps refer throughout to the **original** restricted metric, so repeated perturbations cause no growth in the precision needed. The filtration runs on a module of the same or smaller ring rank at every call. Repeating recognized failures gives the stated expected time. [Published canonical-filtration statement](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean)

## What the rank-two result recovers

For the coefficient graph \(L_h=R(h,m)+R(T,0)\) in \(R^2\) with \(m=2n,\ T=10n\) and binary coefficients of \(h\), the saturated line \(R(h,m)\) has squared normalized determinant \(g_U=\mathrm{GM}(m^2+h\bar h)\le m^2+n\). The ambient squared slope is \(mT>m^2+n\), and two distinct marked lines below the ambient slope would violate the volume inequality. Thus just the first ordinary filtration call recovers \(U\) from any scrambled \(G,J\). On this free line the physical weight is \(H=m^2+h\bar h\), giving \(\operatorname{av}(H)\operatorname{av}(1/H)-1\le n/m^2\), since \(\operatorname{av}|h|^2\le n\) and \(H\ge m^2\). Moreover \(\mu(U)/g_U\le1+n/m^2\) from the word \((h,m)\). For \(n\ge2\) the hidden coefficient-metric theorem therefore recovers a chart and the full shell of \(U\) in zero-error expected quantum quasipolynomial time. The cap calculation on the displayed graph shows all global minima lie on this line. This supplies blind recovery for this particular graph family under arbitrary integral changes of basis. [Graph and its cap calculation](CHOOSING_LOCAL_PEAK_FORECASTS.md) · [Hidden coefficient metric and shell enumeration](../../HIDDEN_IDEAL_METRIC_GRAPH.md)

At the equal-slope endpoint \(T=m\), now allow any integral \(h\). The horizontal line \(R(m,0)\) has squared normalized determinant \(m^2\). Every other marked line projects injectively onto a subideal of \(mR\) in the second track, so has squared normalized determinant at least \(m^2\). Equality in that projection requires the full image \(mR\) and a purely vertical line, equivalently \(h\in mR\). The algorithm hence recovers the horizontal line alone among proper equality spaces if \(h\notin mR\), and both coordinate lines otherwise. Every word with nonzero second track already costs at least \(m^2\); equality requires a signed root in that track and zero first track. In either case all winning words are recovered by solving the returned unary cubes. One can use the hidden-metric result there with constant \(H\). The earlier scaled-dual intersection also treats this equal-selfdual shear. The subspace theorem above does not require equal self-duality. [Scaled-dual intersection prior](../cm-packet-audit/DUAL_INTERSECTION_SHEAR_ACQUISITION.md)

For arbitrary Gram matrices, strictly stable modules have no proper equality subspaces. In particular a field-rank-one module only returns itself. A guarantee on acquiring a global shortest vector in that regime does not follow from equality enumeration.
