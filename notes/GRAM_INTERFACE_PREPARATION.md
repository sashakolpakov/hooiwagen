# Preparing a shortest word from quadratic interactions in the input Gram matrix

Let an integer basis identify the lattice with \(\mathbb Z^d\), with integral positive definite Gram matrix \(G\). Choose any binary tree of the basis coordinates. There is always a written incumbent \(U=\min_iG_{ii}\). No bound on the *numerical* value of \(U\) enters the state arithmetic. The construction returns the exact minimum and a pure uniform state on all attaining words whenever its lists of quadratic interactions fit the available budget. The lists and a sufficient geometric bound are computed from \(G\) alone.

## Which partial words have the same exterior cost?

For coordinates \(S\) in a tree node and complement \(D\), record
\[
                u_S=G_{D,S}z_S,\qquad m=z_S^tG_{S,S}z_S .
\]
For any exterior choice \(y\) the cost is \(m+2y^tu_S+y^tG_{D,D}y\). A class \(u_S\) therefore needs just the least internal energy and its multiplicity, separately for the zero and nonzero flags. If \(S=A\sqcup B\), the two child classes determine both the parent class and the cross term \(z_A^tG_{A,B} z_B\). Indeed changing a representative of either class changes no pairing with an exterior vector. The parent class is the sum of the child classes restricted to its exterior rows. Thus arbitrary stored representatives compute the cross term.

For each child-class pair add the energies and twice the cross term. Discard this candidate when
\[
                 m-u_S^tG_{D,D}^{-1}u_S>U .
\]
The expression is the exact minimum over real exterior coordinates. At the root take the subtracted term to be zero. For each remaining class and flag keep the smallest \(m\), summing products of child multiplicities on ties. Every global minimum survives. More explicitly, its restrictions pass the real-exterior test, and a cheaper child with the same interaction and flag could replace its restriction and strictly improve the global minimum. Conversely every completed record is a physical integer word. This proves completeness including ties. The argument also permits replacing the displayed filter by a weaker necessary condition.

At a leaf \(i\) with nonzero exterior column, enumerate \(|z_i|\le\lfloor\sqrt{U(G^{-1})_{ii}}\rfloor\), which give distinct classes. Check the list size before enumerating. A zero exterior column has only zero and the two signed unit minima for its respective flags, with the unit cases omitted if \(G_{ii}>U\). At a nonzero root, rank the minimizing transitions by a fixed order and give each the product of its child counts. Unrank a uniform integer recursively, splitting each local rank by division. The physical word recovers all interactions, flags and transitions, giving the inverse map and allowing uncomputation. With ordinary finite-precision uniform-amplitude preparation this produces the uniform minimum state to the specified error.

If \(W\) is the maximum retained table size, at most \(O(dW^2)\) internal pairs are tested, plus the explicit leaf charges. A nonzero leaf passes each listed scalar because its real-exterior test is exactly \(z_i^2/(G^{-1})_{ii}\le U\). All integer coefficients, Gram inverses and counts have polynomial bit lengths: every stored physical coordinate satisfies its full-input bound, and the product of the coordinate-box cardinalities bounds all multiplicities. A budgeted scan can stop after a node has more than \(W\) distinct retained keys. Once a key has a passing realization, replacing it by a smaller-energy representative cannot remove it.

## A bound available directly from the Gram matrix

Remove dependent rows and let \(R=G_{D,S}\) denote a full-row-rank selection. Its attainable integer readings belong to \(\Gamma=R\mathbb Z^S\), found by integer normal forms. Their least real full-input energy for a specified \(u\) is
\[
                    u^t\bigl(R(G^{-1})_{S,S}R^t\bigr)^{-1}u .
\]
Every retained reading thus lies in the radius-\(\sqrt U\) ellipsoid in this metric. In any integer basis of \(\Gamma\) with Gram–Schmidt lengths \(\ell_i\) for this metric, the number of readings is at most \(\prod_i(1+\lfloor2\sqrt U/\ell_i\rfloor)\). This follows by fixing the coefficients in reverse order. Each new integer lies in an interval of the stated length. A factor of two covers the flags. These bounds can be checked before the search without enumerating the projected points. The bottom-up recursion can retain fewer keys than the bound.

The same interaction also prices a direct finite-temperature state. For example restrict the initial leaf coordinates to their full-input intervals, using only zero and the signed unit choices on uncoupled leaves if the first shell is the objective. Fix all parent transitions satisfying the reading-ellipsoid test, independently of the internal energy. Replace minimum and multiplicity by sums of the positive weights \(\exp(-\beta m)\). Multiply the two child sums by \(\exp(-2\beta z_A^tG_{A,B}z_B)\) when joining. The cross term is a constant of the child classes. Exact conditional probabilities follow from the ratio of the transition weight to the parent weight. The result is the Gibbs law on the retained nonzero words and all physical minima remain represented. If there are at most \(M_0\) words in the leaf box then \(\beta\ge\log(M_0/\epsilon)\) gives nonminimum probability at most \(\epsilon\) by integral energy spacing. The logarithmic weights and conditional rotations can be computed to the desired error using polynomially many bits because the logarithm of a sum of exponentials changes by at most the largest perturbation of its input log weights, and there are at most \(d\) summands of local errors on a full tree. Exact minimum-and-count arithmetic avoids this numerical step entirely. The finite-temperature bound uses the number of reading-ellipsoid states in this variant.

## Keeping the exact conductor class

The coordinate chart can be any rational direct sum of lines, including a chart for which the original \(L\) has finite-index gluing. Use one primitive generator of the projected lattice on each line. In these ambient integer coordinates let \(\pi_S\) be coordinate projection, \(P_S=\pi_S L\), \(K_S=L\cap V_S\), and \(H_S=P_S/K_S\), where \(V_S\) is the coordinate subspace. These two lattices and the quotient are computed by integer normal forms. Clear a common denominator if the new Gram entries are rational.

Store the joint key
\[
                (Rz_S,\ [z_S]\in H_S,\ {\bf1}_{z_S\ne0}).
\]
For a pair of child classes, add two of their representatives and check that their sum belongs to \(P_S\). This result and its class in \(H_S\) are independent of the representatives: changes lie in \(K_A+K_B\subseteq K_S\). At the root the membership test enforces the entire original \(L\). The proof of minimum, multiplicity and inverse rank then applies unchanged.

For each fixed real interaction \(u\), the possible conductor classes form one coset of the computed subgroup
\[
                 F_S=\operatorname{image}_{H_S}\left(P_S\cap\ker R\right).
\]
Indeed two lifts of \(u\) differ by a vector of the indicated lattice, and every such difference is allowed. Thus the bound for the number of keys uses \(2|F_S|\) times the ellipsoid count in \(\Gamma_S=R P_S\). The order of the entire discriminant quotient need not enter. At \(F_S=0\) the Gram interaction determines the physical conductor class exactly. When \(R=0\) the computation specializes to passing finite gluing classes across an orthogonal tree. Capped scans using only realized keys avoid constructing a table of \(H_S\), even if its order is large.

A leaf with nonzero interaction uses the same scalar bound as before. At a zero-interaction leaf, \(P_i\) has been identified with \(\mathbb Z\) and \(K_i=h_i\mathbb Z\). For a nonzero residue choose all its least absolute representatives. The zero residue has the flags realized by \(0\) and by \(\pm h_i\). Skip values whose energy exceeds \(U\). Enumerate either the smaller residue table or the scalar interval through \(U\). This accounts for all one-dimensional prices without an uncharged loop over large classes. For a Gibbs calculation one may retain exactly these cheapest signed representatives on a zero-interaction leaf when preparing the minimum is the objective. The dense cutoff and finite class can both be expensive on general inputs.

The replay also checks a Gaussian ring-rank-two lattice with \(p=2^{255}-19\), \(\omega=2^{(p-1)/4}\bmod p\), and the authentic prime condition \((x+y)(\omega)=0\) for \(x,y\in\mathbb Z[i]\). Use \(q=3|x|^2+3|y|^2+2\operatorname{Re}(\bar x y)\). Each proper interaction in the indicated pair tree is injective on its integer block, so \(F_S=0\) even though each nonempty proper block has \(|H_S|=p\). The input incumbent \((1+i,-1-i)\) gives cap eight. The recursion tested 99 child pairs, retained at most nine keys per node and prepared four equally weighted words at energy four. An independent original-lattice check verified all four. This example tests large finite glue at small fixed physical rank. [Conductor replay](../code/experiments/gram_boundary_state.py)

## A dense cyclic family of arbitrary height

Take \(n=2m\ge8\), with \(m\) a power of two and \(J\) the signed coefficient rotation. For an arbitrary integer \(M>0\) and \(0\le e<M\), set
\[
 G_0=aI+M\sum_{j=1}^{m-1}(J^j+J^{-j}),\qquad
 a=M\bigl(2+\lceil\cot(3\pi/(4m))\rceil\bigr)+e .
\]
The eigenvalue at \(\theta=(2k+1)\pi/(2m)\) is \(a-M+M(-1)^k\cot(\theta/2)\), by the Dirichlet-kernel formula. The least is at least \(M\), and \(a=O(mM)\). The absolute off-diagonal row sum is \(2(m-1)M\), larger than \(a\) for sufficiently large \(m\).

Pair the coordinates \(i,i+m\), then split contiguous ranges of pairs in a balanced tree. For \(i<j<m\), the off-diagonal matrix between their two-component sites is \(M\left(\begin{smallmatrix}1&-1\\1&1\end{smallmatrix}\right)\). Thus the interaction of a contiguous pair block is determined by its two integer coordinate sums. Their absolute values are \(O(m)\) at the incumbent, including for partial words passing the real-exterior test. Hence there are polynomially many retained classes despite the dense Gram and arbitrary \(M\).

The same polynomial conclusion holds in the sheared integer basis \(C=I+J+J^2\), on input \(G=C^tG_0C\). The matrix \(C\) is unimodular since \(C=(1-J^3)/(1-J)\) and the two determinants are equal. Its inverse is \((1-J)\sum_{j<n}J^{3j}/2\), with coefficients of absolute value at most one in the signed rotation basis. The diagonal incumbent is \(O(mM)\), and a real extension through that cap has \(\|Cz\|^2=O(m)\), hence \(|z_i|=O(n)\) by Cauchy–Schwarz. The exterior interaction of a block is determined by a constant number of such integer boundary digits and interval sums. To see this, expand the nine terms of \(C^tG_0 C\). For each shifted block, at most two pair sites at each end change membership or cross the signed wrap. Remove those sites. The remaining contiguous pieces pair with each exterior piece by one fixed two-by-two block, and their contribution depends only on their coordinate sums. The overlapping boundary sites supply the diagonal terms. There are only constantly many such statistics, each bounded by \(O(n^2)\). This controls actual integer words passing the real-exterior test. It does not require every lattice point in the larger reading ellipsoid to have a small integral representative. The indicated tree is specified by the given pair ordering. A different unknown coordinate presentation would require its own tree acquisition.

An exact degree-eight run used \(M=2^{88}+17\) and \(e=\lfloor M/7\rfloor\). Starting at the sheared basis incumbent \(5703366609564787695070965486\), the recursion obtained minimum \(1282152183545572427574093016\) with 16 equally weighted words. It checked 789,767 pairs, with at most 881 states per node. All ranks and inverse ranks were checked. An independent enumeration in the unsheared chart, used only after preparation, checked 1,712 nonzero vectors and agreed on the full minimum set. No bound on these interface widths is known for arbitrary cyclic inputs. [Exact replay](../code/experiments/gram_boundary_state.py)
