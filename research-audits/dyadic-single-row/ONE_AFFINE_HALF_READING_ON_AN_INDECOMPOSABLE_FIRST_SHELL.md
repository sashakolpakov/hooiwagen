# One affine half-reading on an indecomposable first shell

Exact shortest-vector search on fixed-rank dyadic cyclotomic modules reduces to this decision. Given a positive integral marked lattice, its **known first squared grade**, a shortest word, and a written integral row \(f\), is \((1+f)/2\) integer-valued on the entire physical first shell? In the queries the full ordinary isometry group consists of the signed scalar roots, the lattice is ordinarily indecomposable, and the supplied word specifies one complete orbit. The numerator takes only the values \(0,1,2\) on the shell. Every query also has a written rational point with odd denominator on exactly that grade at which the half-reading fails dyadic integrality.

The reduction uses quasipolynomial quantum preprocessing and polynomially many decisions, with a fixed exponent on the original bit height. It can keep the original conductor and increase ring rank by at most one. A second version uses a deterministic search-to-value reduction down the conductor tower, with query ring rank at most \(\max(r,2)+1\). The oracle must evaluate on actual first words. The explicit local point suffices to settle every unrestricted polynomial-lift test for this same half-reading, always with the same answer. [Invariant search from minimum values](../../INVARIANT_SEARCH_TO_VALUE.md) · [Local and global polynomial-lift criterion](INTEGER_VALUED_POLYNOMIAL_LIFTS_FROM_A_QUADRATIC_SHELL.md)

## The comparison and its two value lattices

Let \(n\ge64\) be a power of two and \(R=\mathbb Z[X]/(X^n+1)\), with fraction field \(K\). A single comparison starts with an integral source Gram for \(q\) on \(L\) of ring rank \(r\), and an integer \(1\le j\le\mu(L,q)\). In the power basis of one new copy of \(R\), let \(J\) be signed cyclic shift, \(e_0=1\), and \(q_0\) ordinary squared coefficient length. Define
\[
 T=4I+J+J^t,\quad
 G_0[(x,t)]=4q(x)+j\,t^t Tt,\quad
 f(x,t)=\sum_{i=0}^{n-1}t_i .
\]
The parity of the tag coefficient sum is invariant under the signed cyclic shift. Thus every comparison uses a single nonzero invariant binary character on the lattice. All marked forms here use the simultaneous scalar action. Since \(-1\) is not an eigenvalue of \(J\), \(T\succ2I\). A signed monomial has \(T\)-grade four. Every other nonzero tag has \(q_0\ge2\) and even integral \(T\)-grade strictly greater than four, hence at least six. Every mixed nonzero word has \(G_0\)-grade at least \(8j\). The shell at the minimum \(4j\) consists exactly of the pure tag roots, together with the pure source firsts when \(\mu(q)=j\).

Thus the half-reading passes exactly when \(\mu(q)>j\). More precisely the additive span of the actual rows \((1,f)\) is either
\[
       \{(u,v)\in\mathbb Z^2:u\equiv v\bmod2\}
       \quad\text{or}\quad \mathbb Z^2.
\]
The roots supply \((1,1),(1,-1)\), and a source tie adds \((1,0)\). This describes the **full** projected value module. Only one Smith factor varies.

For a common local test, let \(u\) have coefficient one at \(0,1,2,4,6,8,10,12\) and zero elsewhere. There are eight coefficients and two adjacent pairs, giving \(u^tTu=36\). Hence \((0,u/3)\) is integral at two and has exact grade \(4j\), with \(f=8/3\). The half-reading is \(11/6\) there. At the odd primes the two signed-root rows already span the local rank-two module. At two their span together with \((1,8/3)\) is the full local module. Equivalently, if \(a+bf\) is integral on the two roots, \(a,b\) are both integral or both strictly half-integral. The latter case fails at \(u/3\). Therefore the coefficient lattice of the span of \(1,f\) allowed by all finite local exact-grade points is always \(\mathbb Z^2\). Any polynomial integer-valued on the whole source is locally integer-valued there by density and continuity, including after adding an arbitrary rational multiple of the grade equation.

## Keeping the first words and forcing the full isometry group

The same comparisons can be made on an ordinarily indecomposable lattice. Use the same integral group \(L\oplus R\) and choose a rational \(K\)-basis of \(L_{\mathbb Q}\). Take a symmetric tag-only perturbation with block \(J^{n/4}+(J^{n/4})^t\). This block is invertible since \(J^{n/4}\) has primitive eighth-root eigenvalues. It vanishes as a quadratic evaluation on the signed roots and on \(u/3\), whose support is disjoint from its \(n/4\)-shift. It also vanishes on the entire pure source.

For each of the \(r\) coordinate inclusions \(A_i:K\longrightarrow K^r\), and for \(A_1\) composed with multiplication by \(X\), append the symmetric cross form whose operator relative to \(G_0\) has upper-right block \(A\), lower-left block its adjoint, and zero diagonal blocks. In ordinary coordinates its upper-right Gram block is \(4G_q A\). These forms are rational and invariant since the maps intertwine the marks and the marks are isometries. Clear each form's denominators by a positive integer. Denote the resulting integral forms, including the tag-only one, by \(C_1,\ldots,C_s\), \(s=r+2\).

For a positive integer base \(B\), set
\[
                  H=B^sG_0+\sum_{\ell=1}^s B^{s-\ell}C_\ell .
\]
Choose \(B\) large enough that \(3G_0/4\preceq B^{-s}H\preceq5G_0/4\). Here and in the isometry argument one can choose it in advance with polynomial bit length. In dimension \(D\), let \(M\ge1\) bound the magnitudes of entries of \(G_0\) and the \(C_\ell\). The relative operator norms of the \(C_\ell\) are bounded by \(DM\,\mathrm{tr}(G_0^{-1})\). Take \(B-1>4DM\,\mathrm{tr}(G_0^{-1})\). For any integral \(H\)-isometry \(U\), its entries have
\[
 |U_{ab}|^2\le (5/3)(G_0^{-1})_{aa}(G_0)_{bb}
\]
by applying the form comparisons to \(Ue_b\) and then dual Cauchy–Schwarz. Compute a common integral upper bound \(V\ge1\) on their absolute values from this inequality. Also require \(B>D^2V^2M+M\). Every entry of \(U^t C_\ell U-C_\ell\) has absolute value less than \(B\). Successively reducing \(U^tHU-H=0\) modulo \(B\) and dividing by \(B\) proves that \(U\) preserves every \(C_\ell\) and \(G_0\).

Consequently \(U\) commutes with their operators relative to \(G_0\). The tag-only operator has kernel \(L_{\mathbb Q}\) and image the tag copy of \(K\), so \(U=\operatorname{diag}(P,Q)\) in these spaces. The inclusions give \(PA_i=A_iQ\), and the extra cross form gives \(PA_1J=A_1JQ\). Hence \(QJ=JQ\), so \(Q\) is multiplication by an element \(\lambda\in K\), and the inclusions force \(P\) to be the very same scalar. The integral tag lattice is preserved in both directions, so \(\lambda\in R^\times\). Preserving the positive tag metric gives \(|\sigma(\lambda)|=1\) in every embedding, by restriction to each real two-dimensional embedding plane. The algebraic integer \(\lambda\) is therefore a root of unity. All \(2n\) scalar roots indeed preserve \(H\). A proper ordinary orthogonal decomposition would provide an integral sign involution distinct from \(I,-I\), impossible in this cyclic group.

Both the pure source and the signed tag roots keep their precise \(B^s\)-scaled grades. The other pure tags cost at least \((3/4)6j B^s>4j B^s\), and the mixed words at least \((3/4)8j B^s>4j B^s\). The local point keeps its exact \(B^s\)-scaled grade as well. This proves every assertion about the shell, its projected rows, and the local witness for the new integral Gram. The projection onto the source used to build the form need not be orthogonal for \(H\). The invariant operators and all scale choices have polynomial bit length in the written comparison.

## Making only comparisons with a known first grade

A scan up to a numerical incumbent could cost exponentially in its bit length. Instead use the tight orbit frame and the following refinement on each input to the value routine. In ordinary dimension \(d\), write \(y=Ax\) for a square, rationally invertible set of integral readings in signed rotation order. A known positive rescaling of the input form has rational Gram \(P\) on these coordinates with \(16I/25\preceq P\preceq16I/9\). The preprocessing also gives a feasible incumbent with \(W_0=\|Ax_0\|^2\) polynomial in \(d\). Keep the actual image of \(L\) throughout. [Tight orbit frame and preprocessing cost](../../TIGHT_ORBIT_READINGS.md) · [Metric refinement with bounded scan windows](SEARCH_AT_TWICE_A_KNOWN_FIRST_MINIMUM.md)

Set \(l_a=16d\,2^a\) and let \(G_a\) be the entrywise nearest-integer rounding of \(l_aP\), with ties to even. It preserves the mark and lies between \(l_a I/2\) and \(2l_a I\). Write \(j_a=\min_{x\ne0}y^tG_a y\). Each stage first, and each first of \(P\), satisfies \(\|y\|^2\le W=4W_0\) by comparison with the incumbent. The difference \(G_{a+1}-2G_a\) has operator norm at most \(3d/2\); using first words of both stages gives \(|j_{a+1}-2j_a|\le 2dW\).

Scan positive integers from one to \(2l_0W_0\) at the first stage. Thereafter scan the positive interval of radius \(2dW\) around \(2j_a\), from its lower endpoint. Use the preceding marked comparison on the actual \(L\) and rounded source cost. At the first failing half-reading the trial \(j\) is exactly the new minimum, so no larger \(j\) is submitted. Every query on the correct path thus has the stated known first grade and orbit. If \(b\) clears the entries of \(P\), stop at \(l_a>b dW\). The difference of \(j_a/l_a\) from the exact minimum in the \(P\)-metric is at most \(dW/(2l_a)\), by evaluating both optimizing words. Rounding to the nearest multiple of \(1/b\) gives that value exactly. Undo the known positive rescaling.

There are polynomially many stages in the input height, with polynomial numerical width at every stage. The supplied grade \(4jB^s\) has polynomial bit length. Alternatively the rational metric \(H/(4jB^s)\) has known grade one in every query. The invariant search-to-value reduction recovers an original shortest vector from these exact values. Its deterministic conductor-tower version resets each line basis in original coordinates, keeping a fixed exponent on input height. Its fixed-conductor version uses one rank-\(r\) value call and polynomially many unary thresholds, with quantum factorization. Obtain a threshold by computing its exact minimum and comparing. At bounded field degree use ordinary fixed-dimensional exact lattice search for fixed ring rank. Amplify the tight-frame preprocessing and the promised decisions over the declared call budget. With exact answers after successful frame acquisition every query remains inside the promise.

On the constructed family the predicate can conversely be answered with one shortest-vector search on the kernel of the \(n\) rotated rows \(fJ^a\), in the submitted metric. This kernel is the pure source since the nonzero tag covector and its rotations span the irreducible rational tag dual. Compare that minimum to the supplied grade. This recovers the exact bit even in an oblique integral presentation. The degree-one arithmetic of the full affine source and the tests on local shells do not perform this search.
