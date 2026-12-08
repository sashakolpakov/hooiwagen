# Unary shortest-vector search on strictly stable marked inputs

Alexander Kolpakov

For any dyadic unary lattice \(I\) of field degree \(n\), with arbitrary ideal class and invariant positive rational metric, fix \(r\ge2\) and give
\[
 L=A_r(I)=\{(x_0,\ldots,x_r)\in I^{r+1}:\ \textstyle\sum x_i=0\}
\]
the sum metric. In the first \(r\) coordinates the written Gram is \((I_r+\mathbf1\mathbf1^t)\otimes G_I\), and the mark is \(r\) copies of \(J_I\). The squared minimum is \(2\mu(I)\). Every nonzero tuple has at least two occupied tracks, and equality forces exactly two opposite shortest source words. Thus one optimizer decodes a source shortest word. The shell formula is an earlier root-lattice construction. [Root-lattice transfer](../../UNIMODULAR_GUARDED_SQRT_SVP.md)

Write \(g(I)=\operatorname{covol}(I)^{2/n}\), and for a marked rational space \(W\) of ring rank \(s\) write \(g(W)=\operatorname{covol}(L\cap W)^{2/(ns)}\). At every \(1\le s\le r\),
\[
 \min_{\dim_K W=s}g(W)=(s+1)^{1/s}g(I).
\]
The attaining spaces are exactly the \(\binom{r+1}{s+1}\) coordinate zero-sum spaces on \(s+1\) tracks. Any other \(W\) of that rank has \(g(W)\ge(s+2)^{1/s}g(I)\). Gaudron and Rémond's Proposition 7.2 already gives the sharp height of the exterior power of \(A_r\), including for exterior vectors which need not be decomposable. We spell out the coordinate spaces and their effect on the search reduction. [Gaudron–Rémond, Proposition 7.2](https://arxiv.org/pdf/1109.2812#page=13)

Use a field chart for the proof. Write a basis of \(W\) as columns of an \((r+1)\times s\) matrix, and \(p_T\) for the minor on the \(s\)-row subset \(T\). Let \(C=L\cap W\). Each nonzero \(p_T\) defines an injective coordinate projection whose image \(C_T\) is a full sublattice of \(I^s\). Cauchy–Binet at each embedding and superadditivity of the geometric mean give
\[
  \operatorname{covol}(C)^{2/n}\ \ge\
     \sum_{T:p_T\ne0}\operatorname{covol}(C_T)^{2/n}
     \ \ge\ \#\{T:p_T\ne0\}\,g(I)^s .
\]
Indeed all terms use the same domain lattice in \(K^s\) and unary metric factor. The embedding Jacobians squared are \(\sum_T|\sigma p_T|^2\) for the whole matrix and \(|\sigma p_T|^2\) for a projection. This accounts for arbitrary nonprincipal \(I\) without choosing an integral field generator.

Normalize one nonzero row minor to the identity by a column basis change. The remaining rows sum to \((-1,\ldots,-1)\), so each of the \(s\) columns has at least one further nonzero entry. Each entry gives a distinct single-row exchange with nonzero determinant. With just \(s+1\) nonzero minors there is exactly one such entry in each column. If these entries occur in two different rows, exchanging the two corresponding identity rows gives an additional nonzero minor. Hence there is only one additional nonzero row and it is \((-1,\ldots,-1)\). This is precisely the coordinate zero-sum space. On that space the lattice is \(A_s(I)\), whose track Gram has determinant \(s+1\). This proves both attainment and the gap.

Since \((s+1)^{1/s}\) decreases strictly in \(s\), all proper **marked** subspaces have slope above the ambient one. Ordinary unmarked equality can behave differently. A solver receiving the full list of rank-specific minimum determinants and their attaining spaces still has to optimize at least one copy of the unknown unary lattice to use the displayed shell formula. Concretely, in degree four on \(I=\mathbb Z[\zeta_8]\) compare the two positive weights \(49\) and \(51+10\sqrt2\). Both have geometric mean \(49\) and give the same marked determinant values and spaces at every rank. In the second metric signed roots cost \(51\), and every other nonzero integer word costs at least \(2(51-10\sqrt2)>51\). The two resulting squared minima are \(98\) and \(102\). This is a separation for determinant data alone; the complete Grams distinguish the inputs. [Algorithm for all minimum-slope subspaces](ALL_EQUAL_SLOPE_SUBSPACES.md)
