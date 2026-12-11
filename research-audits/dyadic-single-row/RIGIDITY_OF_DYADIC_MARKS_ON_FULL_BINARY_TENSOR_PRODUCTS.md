# How a dyadic scalar mark restricts a full tensor product of binary lattices

Suppose a lattice of ordinary rank \(N=rn=2^h\) has an integral isometry \(J\) with \(J^n=-1\), \(n\ge2\) dyadic. If its Euclidean lattice is an integral tensor product \(P=B_1\otimes\cdots\otimes B_h\) of binary lattices, it is an orthogonal sum of **at least \(n\) identical lattices of rank at most \(r\)**. The product basis and an action on the individual factors need not be supplied. In unary rank it is a scaled ordinary cube. This is a structural statement about the full tensor. General rational sections of such a tensor have a different metric and point set.

All projective firsts (shortest vectors modulo sign) of a binary tensor product are products of projective firsts of the factors. This follows from the elementary \(3/2\) gap at a nonpure first split in the [binary tensor ball proof](COMPLETE_TRANSLATED_LISTS_IN_PRODUCTS_OF_BINARY_LATTICES.md). In an individual binary factor either no two projective firsts are orthogonal, or the factor is a scaled square. Indeed two perpendicular equal shortest vectors form a basis: a coset outside their span over \(\mathbb Z\) would have a nonzero representative with both coordinates at most \(1/2\) in absolute value and norm strictly smaller than theirs. In a square there are precisely two projective firsts. Consequently the graph on the projective firsts of \(P\) joining nonperpendicular pairs consists of \(2^s\) disjoint cliques, where \(s\) factors are squares. Two products have nonzero pairing exactly when their choices agree in each square factor.

The mark permutes these cliques. The isometry \(J^{n/2}\) squares to \(-1\), so it is skew-adjoint and \(x\perp J^{n/2}x\) for every vector \(x\). It takes each clique to a different one. The cycle length of a clique divides \(n\) since \(-1\) fixes projective lines; any proper divisor of \(n\) divides \(n/2\). Every cycle thus has length \(n\). In particular \(2^s\ge n\). The square factors supply an integral orthogonal direct sum of \(2^s\) copies of the remaining product (with a common scale), each of dimension \(N/2^s\le r\). This does not require the nonsquare firsts to span their factors. Given the input Gram and mark, the [ordinary orthogonal decomposition algorithm](../../INDECOMPOSABLE_REDUCTION.md) and fixed-dimensional exact SVP on each returned summand recover a shortest word on this class without learning the hidden factors. For any input the maximum returned component rank is itself measurable.

## A finite precision at which a full product would have to be exact

Clear denominators of the given Gram to obtain a positive integral \(G\) on the input basis. Set \(H=\max_iG_{ii}\). Suppose an ordinary unimodular rechart makes a tensor-product Gram \(P\) of real binary positive forms satisfy
\[
                 (1-\epsilon)G\ \preceq P\preceq(1+\epsilon)G,
           \qquad 0\le\epsilon<1/(40N^2H^2)
\]
in the original coordinates; any common positive rescaling of the approximant can be absorbed into one factor. Then \(G\) itself is a tensor product in some integral basis. In particular the orthogonal small-component solver above applies even if \(J\) was only assumed to preserve \(G\).

Choose a Gauss-reduced basis in each hidden binary factor, with larger squared length \(b_i\). The corresponding dual covector extracting its second coordinate has squared norm at most \(4/(3b_i)\) by binary reduction. Their tensor product is an integral nonzero covector on the full lattice. It is nonzero on at least one original basis vector, of squared \(P\)-length \(\le(1+\epsilon)H\). By Cauchy,
\[
                  \prod b_i\ \le (4/3)^h(1+\epsilon)H.
\]
Every vector of the hidden product basis therefore has squared length at most this bound in \(P\) and at most \(3NH\) in \(G\). In that *integral* basis the two Grams have entries of absolute value at most \(3NH\), and corresponding entries differ by at most \(3\epsilon NH\) by the form inequalities and Cauchy for the relative self-adjoint error.

Regard the entries as an \(h\)-way array, with a four-valued index (row bit, column bit) for each binary factor. Every \(2\)-by-\(2\) minor across one index against the rest vanishes in \(P\). It is an integer of absolute value at most \(36\epsilon N^2H^2<1\) in \(G\), so also vanishes there. With \(G_{00}>0\) (all bits zero) these identities factor the array: multiply the \(h\) two-by-two principal slices obtained by varying the two bits of a single factor only, and divide by \(G_{00}^{h-1}\). The formula follows successively from the minors with the baseline entry and has only positive-definite factor Grams, as each such slice is a principal submatrix. This proves exactness. The required precision has \(O(\log N+\log H)\) bits and the approximant need not be produced for the small-component search.

There is a separate lower bound without integral precision using the normalized minimum. Each binary factor has squared minimum divided by squared determinant scale at most \(2/\sqrt3\), from the same reduced-basis formula. Minimum and normalized determinant scales multiply. Therefore any \(G\) with \(aP\preceq G\preceq bP\) satisfies \(\mu(G)/\det(G)^{1/N}\le(b/a)(2/\sqrt3)^h\). In particular a linear normalized minimum cannot come from a bounded-distortion full binary product at growing \(N\), even without a compatible ambient mark. This bound, and the finite-precision statement, allow arbitrary unimodular recharting on the same ordinary lattice.

## A cap requirement for marked sections in small orthogonal components

More generally let \(V\) be any marked ambient lattice with \(J^n=-1\) isometric on the **ambient** metric, whose ordinary orthogonally indecomposable summands have dimensions at most \(b\). Let \(F:I\hookrightarrow V\) be an integral map commuting with the scalar mark from any unary fractional ideal. For any nonzero \(y=F(x)\) one can form a nonzero integral native reading \(Y\in R\) of \(x\) satisfying
\[
                        \|Y\|_{\mathrm{coeff}}^2
                              \ \le b^3\,\|y\|^2/\mu(V).
\]
Choose an indecomposable block \(B\) on which the projection of \(y\) is nonzero. By Euclidean transference \(\lambda_{\dim B}(B^\vee)\le\dim B/\lambda_1(B)\) there is an integral dual reading on \(B\) nonzero on this projection, of length at most \(b/\sqrt{\mu(V)}\). Extend it by zero to \(V\), calling it \(\ell\). Uniqueness of the finest ordinary orthogonal decomposition implies that \(J\) permutes these blocks. The orbit length \(f\) of \(B\) divides \(n\), and \(B\) is stable under \(J^f\). The latter satisfies \((J^f)^{n/f}=-1\); \(X^{n/f}+1\) is irreducible over \(\mathbb Q\), hence \(n/f\le\dim B\le b\). Set \(Y=\sum_{j=0}^{n-1}\ell(J^{-j}y)\zeta^j\). Its constant term is nonzero; on the entire source this is an integral \(R\)-linear reading. In the sum of squared coefficients every block projection in the indicated orbit occurs \(n/f\) times, each tested against a covector of the stated length. Summing gives the bound.

The [dyadic ideal-class measurement theorem](../../IDEAL_CLASS_MINIMUM.md) gives a constant \(c>0\) such that on all but an exponentially small fraction of canonical unitary classes every nonzero integral native scalar reading on every nonzero word has mean absolute embedding value greater than \(c n^{3/4}\). The coefficient norm dominates this mean by normalized Parseval and Cauchy. Thus on these classes every such embedding and every nonzero source word satisfy
\[
                       \|F(x)\|^2/\mu(V)>c^2 n^{3/2}/b^3.
\]
This applies to arbitrary choices of the embedding and binary factors for a full marked product, with \(b\le\dim(V)/n\) by the clique theorem. For the standard coefficient cube the ordinary block rank is one for *any* number of tracks. The bound explains why enumerating a centered ambient ball at the small ratios of the binary list theorem cannot cover all inputs in these ambient models, even with the best embedding for the chosen word.

The same proof prices a rational translated center. If the orthogonal projection of \(z\) onto the real source span is \(F(w)/d\), where \(w\in I\) and \(d\) is a positive integer, any hit \(\|F(x)-z\|^2\le C\mu(V)\) with \(dx\ne w\) implies \(d^2 C> c^2 n^{3/2}/b^3\). Apply the centered inequality to \(F(dx-w)\) after projecting; if \(dx=w\), the center identifies the candidate directly. Arbitrary non-source shifts with large denominators and recovery from short preimages of an integral projection have different constraints.

## Freely chosen reduced shapes on the coefficient tracks

There is a bound even when the ambient product metric does not preserve the scalar mark. Write the coefficient cube in \(m\) tracks \(R^m\), padding with zero coordinates to dimension \(N=2^h<2mn\) if needed (take \(N=mn\) if already dyadic). Fix its ordinary tensor axes. Allow arbitrary positive binary factor shapes that are Gauss-reduced in these axes, with unknown scales and either sign. Also allow *any* integral marked embedding \(F:I\hookrightarrow R^m\), including an arbitrary integral scalar-linear change of tracks before evaluation. On the same classes as above, every nonzero word obeys
\[
            \frac{\|F(x)\|_H^2}{\mu(P,H)}
                > \frac{c^2 n^{3/2}}{N}
                \ge \frac{c^2\sqrt n}{2m}.
\]
Indeed after dividing each factor by its squared minimum, its reduced Gram dominates \(\tfrac12 I_2\): its first diagonal is 1, its second at least 1, and its off-diagonal has absolute value at most \(1/2\). Tensor multiplication and multiplicativity of the minimum give \(H/\mu(P,H)\succeq I_N/N\). At least one track of \(F(x)\) is a nonzero integral native scalar reading; its Euclidean coefficient norm dominates its mean absolute embedding value. Combining these two estimates gives the claim for every embedding and all such shapes simultaneously. In particular at fixed track count even the best centered choice from this family misses the polylogarithmic regime of the [affine section search](SEARCHING_TENSOR_SECTIONS_WITH_UNKNOWN_BINARY_SHAPES_AND_A_LATTICE_OF_CENTERS.md) on almost every canonical unary class. The proof depends on having actual native readings in the reduced coefficient axes. Unrestricted ordinary changes of axes, a freely moving center lattice, and exact section optimizers that avoid the ambient list require separate analysis.
