# Coordinate cuts of an actual short-word ball on a primitive cyclotomic line

Consider canonical unitary ideal classes in the dyadic cyclotomic field \(K\) of degree \(n\). A representative \(I=J/\bar J\), in its canonical metric, is an ordinary integral unimodular lattice. Write \(\mu(I)\) for its squared minimum. The class count is at least \(e^{-O(n)}n^{n/4}\). For a proportion \(1-e^{-\Omega(n)}\) of these classes, \(\mu(I)\ge c n\) for an absolute constant \(c>0\). [Class count and linear minima](../../IDEAL_CLASS_MINIMUM.md)

Use any unary presentation from the polynomial-modulus construction. Its scaled near-isometric map \(S:I\to R^2\) satisfies
\[
        (1-\epsilon)D^2\|x\|^2\le \|Sx\|^2\le(1+\epsilon)D^2\|x\|^2,\qquad 0<\epsilon\le1/2.
\]
In unary rank the original scale is one by unimodularity. Its image is \(P=R^2\cap K v\) for a nonzero pair \(v\), and the graph agrees with \(P\) throughout a cubic ball of squared cap \(B_{\rm cap}\ge 8D^2 n^2\). The cited compiler gives at least this cap, including for unweighted transfer. Fix any uniform exponent \(A\) with \(B_{\rm cap}\le(2n)^A\). Equivalently, the argument applies to every primitive presentation with these promises, regardless of how it was obtained. Its graph contains the entire line lattice \(P\). [Primitive section, metric and cap](A_POLYNOMIAL_MODULUS_AND_ONE_CUBIC_OUTPUT_AT_THE_ORIGINAL_MINIMUM.md)

For all but an \(e^{-\Omega(n)}\) fraction of the classes, simultaneously for all such presentations and all binary trees of the \(2n\) single coefficient coordinates, the following conclusions hold for all sufficiently large \(n\).

* With \(B'=\lceil(1+\epsilon)D^2n^2\rceil\), the flattening of the indicator of **actual graph words of squared energy at most \(B'\)** at an edge of the tree contains an identity matrix of order \(2^{\Omega_A(n\log n)}\).
* There is a fixed \(K_A>0\) such that the cap \(B''=\lceil(1+\epsilon)D^2 K_A^2 n\rceil\) gives an identity matrix of order \(2^{\Omega_A(n)}\). This cap is at most a constant depending only on \(A,c\) times the actual cubic minimum. Both assertions also hold for every sequential order. They require completed short words on both sides.

The same rank bounds hold if one uses any larger cap up to \(B_{\rm cap}\). They also hold at a single attained cubic grade below the respective cap, chosen separately for each presentation and radius but simultaneously for all trees. Even the original grade may be fixed at the same time. The off-diagonal entries of the indicated submatrix are excluded by the modular equation itself. A short-coefficient alphabet suffices at every site. The proof counts exact rank over any field. It supplies no estimate on relative-error approximation to the cap state or on rank at the exact minimum.

## Short sparse words and projection rank

Fix a small \(\alpha>0\) depending only on \(A\). Each nonzero integral pair \(w\) specifies one saturated module \(R^2\cap Kw\), hence one ideal class. The number of pairs supported on at most \(2\alpha n\) ordinary sites and of squared norm at most \((2n)^A\) is at most
\[
          2^{2n}\bigl(1+2(2n)^{A/2}\bigr)^{2\alpha n}.
\]
For example \(\alpha=1/[64(A+1)]\) makes the proportion of classes specified this way \(e^{-\Omega(n\log n)}\). Taking the union of the class counts also over the at most \(n\) common Galois reindexings has the same bound. Discard those classes, principal classes, and the classes without the cited lower bound on \(\mu(I)\). In every remaining class both tracks of a primitive presentation are nonzero, since a one-track saturated line is free. None of its primitive lines contains any nonzero short pair with the indicated support and coefficient bound.

In the coordinate tree take a node with between \(\lfloor\alpha n\rfloor\) and \(2\lfloor\alpha n\rfloor\) leaves by descending to a lowest node above the lower threshold. Write \(T\) for that set and \(s=\operatorname{rank}_{\mathbb R}(\operatorname{pr}_T S)\). At least \(|T|/2\) positions are in one track. Each nonzero track is multiplication by a nonzero field element in a unary chart, hence its real extension is invertible. The selected coordinates in that track give independent real readings. In particular \(s\ge |T|/2\).

## Many distinct prefixes of completed words

For \(\sqrt n\le R_0\le n\), let \(Y=I\cap B(0,R_0)\) in the original ordinary Euclidean space. Its cardinality is at least \((R_0/\sqrt n)^n\). Indeed averaging lattice counts in translates of the radius-\(R_0/2\) ball gives its volume, since the covolume is one. Translate the points of a winning fiber by one of its points to put all differences in \(Y\). The smaller ball contains a cube of side \(R_0/\sqrt n\).

For each fixed projection \(p=\operatorname{pr}_T Sx\), the words \(x\in Y\) lie in an affine space of dimension \(n-s\), inside a ball of radius at most \(R_0\) there. Their mutual distances are at least \(\sqrt{cn}\). Packing gives at most \((1+2R_0/\sqrt{cn})^{n-s}\) words for that projection, including the dimension-zero case. Writing \(k=R_0/\sqrt n\ge1\), there are at least
\[
          \frac{k^n}{(1+2k/\sqrt c)^{n-s}}
          \ \ge\ \frac{k^s}{(1+2/\sqrt c)^n}
\]
distinct physical prefixes of completed words. At \(R_0=n\) this is \(2^{\Omega_A(n\log n)}\). At \(R_0=K_A\sqrt n\), choose \(K_A\) fixed so that \(K_A^{\alpha/3}>2(1+2/\sqrt c)\). Then \(s\ge\alpha n/3\) for sufficiently large \(n\), and there are at least \(2^n\) prefixes. This second radius also satisfies \(R_0\le n\) eventually.

Pick one completion \((p_i,s_i)=Sx_i\) per distinct prefix. The diagonal pairs all have squared norm at most \((1+\epsilon)D^2R_0^2\). If \(i\ne j\) and \((p_i,s_j)\) were a graph word, subtracting \((p_j,s_j)\) would give a nonzero graph word \((p_i-p_j,0)\) supported on \(T\). Its squared norm is at most \(4(1+\epsilon)D^2R_0^2\le B_{\rm cap}\). It must belong to the primitive line by cap agreement. This contradicts the short sparse-word exclusion. In particular the \(s_i\) are distinct. Selecting these rows and columns gives the claimed identity matrix. Deleting the zero word, if requested, removes at most one diagonal witness.

For a single exact shell, partition the whole \(Y\) by \((\|x\|^2,\|Sx\|^2)\) before choosing a tree. Both grades are integers, so there are at most \((\lfloor R_0^2\rfloor+1)(\lfloor B_{\rm cap}\rfloor+1)\) bins. Use a most populous bin in the same projection and fiber-packing proof for every tree. Dividing the prefix bound by this polynomial preserves both claimed exponents. All diagonal pairs now have the specified two grades while every off-diagonal pair still fails graph membership. The choice gives existence of the grade and can depend on the presentation.

Finally the cubic graph minimum lies in the primitive line. A mapped original first is in the compiler cap since \(\mu(I)\le n\). Every nonzero primitive-line word costs at least \((1-\epsilon)D^2cn\). This verifies the comparison of the second cap to the first grade. The argument uses both global completability and large class minimum, extending earlier estimates for unrestricted boundary tables and for forward prefixes individually meeting an energy budget. It leaves room to optimize a smaller distinguished set of words or to eliminate an arithmetic constraint before forming a tensor. [Earlier state widths in a calibrated transform](MINIMUM_AND_FULL_STATE_WIDTH_OF_A_CALIBRATED_IDEAL_TRELLIS.md) · [Complete modular cuts across presentations](LARGE_TRELLIS_AND_TREE_CUTS_FOR_DYADIC_CYCLIC_GRAPHS.md) · [Direct arithmetic search on large-width graphs](OPTIMIZING_LARGE_WIDTH_DYADIC_GRAPHS_BY_AN_EXACT_LINE_AT_LOWER_PRECISION.md)
