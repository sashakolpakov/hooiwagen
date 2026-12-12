# Pricing a translated orbit of binary characters

Alexander Kolpakov

Let \(O=\mathbb Z[\eta]\) be the dyadic cyclotomic ring of degree \(m\), and let a physical arm \(T\) of \(O\)-rank \(r\) carry its marked positive definite rational form \(q\). All characters below are additive maps to \(\mathbb F_2\), evaluated as the integers zero and one in the objective. Use the **actual** binary image \(V\) of the arm in the written residue quotient modulo twice that quotient, or equivalently pull the characters back to \(T/2T\). Smith or Hermite normal form gives the binary matrices. Put \(U\chi(c)=\chi(\eta^{-1}c)\). Thus \(U^m=1\) in characteristic two. Suppose the priced characters belong to

\[
                 \{\alpha+U^j\psi:0\le j<m\}.
\]

With arbitrary signed rational weights, two affine optimizations of \(O\)-rank at most \(r+2\) recover the exact physical objective and preserve its minimizing words. Both readings and the positions can be discovered in polynomial time. The calls can enforce a nonzero physical part with the explicit overhead below.

## One reading, many positions

The \(O\)-linear reading \(D_\psi(c)=\sum_{j=0}^{m-1}(U^j\psi)(c)\eta^j\pmod{2O}\) records all shifts of \(\psi\). Multiplication by \(\eta\) rotates its bits; the wrap sign disappears modulo two. Introduce one integral auxiliary lane \(y\in O\) with \(y\equiv D_\psi(c)\pmod{2O}\). To price \(\sum_j w_j(U^j\psi)(c)\), choose rational \(s>0\) with \(s\ge\max_j|w_j|\) and target \(t_j=(1-w_j/s)/2\). For a bit \(v\),

\[
            \min_{y_j\equiv v\pmod2}s(y_j-t_j)^2=s t_j^2+w_jv.
\]

Indeed \(0\le t_j\le1\), and the lifts zero and one achieve the respective parity minima. Unused positions have target \(1/2\); their contribution is constant. The auxiliary Gram is the mark-invariant coefficient form \(sI\), even when the affine target varies by position. Subtract the known constant \(s\sum_jt_j^2\) from the oracle value. Repeated characters can use a single chosen position, and fixed affine bit complements change only the sign of the weight and an additive constant. [Exact high-bit prices](EXACT_HIGH_BIT_GLUE_PRICES.md) · [Mixed-precision arm prices](MIXED_PRECISION_GLUE_PRICES.md)

## Two affine calls for the translated orbit

Collect the weights into \(w_j\) and put \(W=\sum_j|w_j|\). For \(b=0,1\) let \(f_b(c)=\sum_j w_j(b+(U^j\psi)(c)\bmod2)\), where the bit in parentheses is evaluated as zero or one. Use the preceding lane with weights \((-1)^b w_j\), and add \(b\sum_j w_j\) to its corrected value. A second lane reads \(D_\alpha(c)\). With coefficient scale \(\Lambda>2W\), put its target at \(b\) in position zero and at \(1/2\) elsewhere. After subtracting \((m-1)\Lambda/4\), the second lane charges exactly \(\Lambda\mathbf 1_{\alpha(c)\ne b}\). Both congruences use the same physical word. HNF gives an integral basis of the joint direction lattice; rational targets and the original physical metric give an ordinary marked affine CVP.

For each physical word the correct branch has adjusted cost \(q(x)+f_{\alpha(c)}(c)\). The incorrect branch costs strictly more than this, because \(|f_1-f_0|\le W\). Taking the smaller **adjusted** optimum of the two calls therefore returns the true minimum. The physical projections of the minimizing lifts in all winning branches are exactly the original minimizing words, including ties. One witness per call suffices to return one minimizing word. Auxiliary ties at integer targets have no effect on this statement.

If the physical origin is forbidden, the two calls mean two **physically nonzero** optimizations. Here is the cost using ordinary affine CVP. A written nonzero incumbent \(x_0\) gives the common physical cap \(B=q(x_0)+2W\) for all true minimizers. In a written integral basis with Gram \(G\), choose \(e\ge1\) with \(2^e>\sqrt{B\max_i(G^{-1})_{ii}}\). For \(\pi=1-\eta\), \(\pi^{me}T=2^eT\), so that lattice contains no nonzero physical word through \(B\). For each \(0\le j<me\), try the \(2^r-1\) nonzero cosets of \(\pi^{j+1}T\) in \(\pi^jT\), intersecting both congruences on the same physical coordinate. These disjoint guards cover every possible physical minimizer; words outside the cap cannot win either branch globally. This costs at most \(2me(2^r-1)\) affine calls of the same rank, with polynomial-bit bases and targets. Zero is automatically admitted when it is permitted. The precision, auxiliary weights and adjusted comparisons have polynomial bit cost in the input and price list. [Physical-zero guards](JOINT_PROJECTED_SUBSPACE_AVOIDANCE.md)

## Recovering the reading and the translate

Drop constant terms and combine coincident characters on the actual arm. An empty or singleton support is immediate. For \(k\ge2\) distinct priced characters, fix one, \(\chi_i\). Try every other \(\chi_j\) and every \(1\le h<m\). Solve the binary linear system

\[
           (1+U^h)\psi=\chi_i+\chi_j.
\]

For a consistent system take **any** solution, put \(\alpha=\chi_i+\psi\), and check directly by hashing all \(m\) shifts whether the resulting translated orbit contains the entire support. If a representation exists, rephase its exponents so that \(\chi_i\) has exponent zero. Among the other exponents choose \(h\) of least dyadic valuation. Every needed exponent lies in the subgroup generated by \(h\) in \(\mathbb Z/m\), since \(m\) is a power of two. Any two solutions of the displayed system differ by a character fixed by \(U^h\) and hence by every required power of \(U\). All the required values of \(\chi_i+(1+U^j)\psi\) are therefore independent of the chosen solution. This proves recognition in at most \((k-1)(m-1)\) binary solves plus shift and support comparisons. It also certifies failure of this particular representation when every trial fails.

For a genuine gain, take \(V=(O/2O)^2\) and let \(\alpha,\psi\) read coefficient zero on the first and second tracks respectively. The \(m\) characters \(\alpha+U^j\psi\) occupy \(m\) distinct ordinary rotation orbits: simultaneous rotation preserves their relative displacement. The two calls above still use just two auxiliary lanes. If \(\alpha\) is itself fixed by \(U\), the bank is already the single ordinary orbit of \(\alpha+\psi\) and needs only the first construction. A general binary bank need not admit a translated-orbit representation. The recursive cost of solving the resulting affine problems is separate from recognition and rank compression.

For field degree four and a full binary reading of one track, an independent exhaustive check considered all 1,940 sets of one through four distinct nonconstant characters. The recognition test agreed with direct enumeration over all readings and translates, accepting 144 sets. [General syndrome acquisition](JOINT_BINARY_SYNDROME_SELECTION.md)
