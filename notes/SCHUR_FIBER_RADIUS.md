# Exact affine-fiber decoding along a coefficient flag

Let \(I\) be a rank-one lattice over \(K=\mathbb Q(\zeta_{2n})\), \(n\) dyadic, with positive integral Gram \(G\) and its scalar action. Write \(g=(\det G)^{1/n}\), \(\mu=\min_{x\ne0}q(x)\), \(\rho=\mu/g\) and \(\ell\) for the input bit length. The following test uses the squared norm of an actual orthogonal projection of \(I\). Its computable fiber conditions retain the congruence between the two halves of a vector for arbitrary fractional ideals. The final bound shows how large the lists of projections must sometimes be.

## The reduction

Choose any rational ideal chart obtained by the orbit of a nonzero written basis element. Split its coefficient positions into even and odd powers of \(\zeta\), then split each half in the same way over \(\mathbb Q(\zeta^2)\). Stop at a prescribed dyadic degree \(m\ge2\). At a node \(P\) write its physical coordinates as \((a,b)\) in the two halves. Compute
\[
             C=\{a:(a,0)\in P\},\qquad Q=\{b:\exists a\ (a,b)\in P\}.
\]
Give \(C\) the restricted metric and \(Q\) the orthogonal quotient metric. Both are full fractional ideals in coordinates over the half field, since its scalar action preserves the subspace of the first half, acts isometrically, and induces its irreducible representation on each half. No compatibility of the ideal class with field extension is required. If the ambient block Gram is \(\left(\begin{smallmatrix}A&H\\H^{\mathsf T}&D\end{smallmatrix}\right)\), then
\[
 q(a,b)=q_C(a+A^{-1}Hb)+q_Q(b),\qquad
       G_{Q,\mathrm{ambient}}=D-H^{\mathsf T}A^{-1}H.
\]
For each \(b\in Q\), an integral lift \((a_b,b)\in P\) is computed by solving the projection equations on a basis of \(P\). Its fiber has first coordinates \(a_b+C\). [Earlier scalar Schur identities](SCALAR_SCHUR.md)

Fix a rational \(\gamma>1\), a leaf output budget \(S\ge1\), and a nonnegative cap \(B\). Each call returns the complete list through \(B\), including zero, or reports an unresolved cap. Terminal calls use exact Euclidean enumeration, returning unresolved as soon as more than \(S\) points have been seen. At degree two this is an ordinary Gaussian disk. In degree \(m\) one can first compute all Voronoi relevant vectors in \(2^{O(m)}\operatorname{poly}(\ell)\) time and traverse the ball starting at zero. Every nonzero lattice point is outside the central Voronoi cell and has a strictly norm-decreasing neighbor obtained by subtracting a relevant vector. Thus the traversal visits every point and stops in \((S+1)2^{O(m)}\operatorname{poly}(\ell)\) time. [Micciancio and Voulgaris](https://eccc.weizmann.ac.il/report/2010/014/)

At an internal node compute the two child lists once at the same cap. Propagate an unresolved child status. The entire zero fiber comes from the list of \(C\). For each nonzero \(b\) on the list of \(Q\), put
\[
      t_b=-a_b-A^{-1}Hb,\qquad R_b^2=B-q_Q(b) .
\]
The desired values of \(a-a_b\) are exactly the words of \(C\) within distance \(R_b\) of \(t_b\).

* If \(R_b^2\le g_C/\gamma^2\), use the published rank-one list decoder, where \(g_C=(\det G_C)^{1/\operatorname{rank}_{\mathbb Z} C}\) in a lattice basis. The irreducibility of the half-field action implies \(\mathrm{nd}_{\min}(C)=\sqrt{g_C}\). Indeed the span of the first canonical filtration term is stable under the scalar action, so it is the full space. The decoder has a constant list bound \(L_\gamma\), and its certified radius covers the requested ball. Filter its output using the exact radius and lift the results.
* For a larger radius, an optional deterministic dual test can certify an empty fiber. Take a prescribed, polynomial-size collection of lists of at most \(k\) independent integral covectors of \(C\), determined independently of \(B\). For example take contiguous windows of length at most \(k\) from an LLL-reduced dual basis. For the row map \(U\), give its image the metric \((UG_C^{-1}U^{\mathsf T})^{-1}\), using matching basis coordinates. The squared distance from \(Ut_b\) to the lattice \(UC\) in that metric lower bounds the squared distance to \(C\). This follows by orthogonally projecting onto the span of the dual vectors. Compute it by exact rank-\(k\) CVP. A lower bound strictly above \(R_b^2\) eliminates the fiber. If the tests do not exclude a larger-radius fiber, return unresolved.

Without the optional dual tests a sufficient condition at each internal node is \(B-\mu(Q)\le g_C/\gamma^2\). The algorithm itself verifies the radius for every projected word it actually processes. The list-decoding guarantee includes a bound on the number of outputs depending only on \(\gamma\), even if the returned radius exceeds the requested one. Rational metrics can be scaled to integral Grams. [Published radius and list size](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

**Theorem.** If \(m,k=O(\log^2(2n))\) and \(S\le 2^{O(\log^2(2n))}\), a cap test and the optimization test below take bounded-error quantum \(n^{O(\log n)}\operatorname{poly}(\ell+\operatorname{bits}(B))\) time. A complete answer gives every vector through the cap. At the actual minimum the test suffices to find every shortest vector whenever all its checks succeed.

The number of structural nodes is below \(2n\). If the largest successful child list has size \(M\), the parent list has at most \((1+L_\gamma)M\) words. Thus all successful lists have size at most \(S(1+L_\gamma)^{\log_2 n}\), independently of the indices of the gluing congruences. Each lift uses one affine decoder or the stated lower-dimensional dual projections. The same bound controls work before an unresolved outcome. Amplifying the quantum calls across the bounded total call count preserves the asymptotic time.

To bound coefficient heights, order the root coordinates by bit reversal, so every node is a contiguous interval \([s,t)\). Put \(V_j\) equal to the span of the first \(j\) coordinates. The node lattice is the image of \(I\cap V_t\) in \(V_t/V_s\), with the orthogonal quotient of the restricted root metric. Restriction to the first half and quotient by it give exactly the two child intervals. These descriptions follow by projecting the lattice and by associativity of minimizing a positive quadratic form over nested real subspaces. Every interval lattice and its Gram can therefore be computed directly by rational linear algebra and HNF on the root input. The defining data, lifts, targets and comparisons have polynomial bit length by the usual minor and eigenvalue bounds. In particular a word of Gram norm at most \(B\) has polynomial-bit coordinates in the computed interval basis.

For optimization, use integer caps between zero and \(G_{11}\). The property “complete and containing only zero” is downward closed. Indeed all smaller projected lists shrink, every previously certified fiber still meets its radius or exclusion test, and the leaf budgets still suffice. Binary search for the first cap at which this property fails. If it returns a complete nonzero shell, its least energy is the exact minimum and the returned ties are complete. Otherwise the chosen flag and tests leave this cap unresolved. If the test succeeds at \(\mu\), binary search reaches exactly \(\mu\). The comparisons use polynomially many cap bits.

## A mixed fiber and a growing-ratio case

In degree four take \(I=(17,\zeta_8-2)\) with coefficient norm. At the cut to \(\mathbb Z[i]\) one has \(Q=\mathbb Z[i]\), \(C=(17,i-4)\), \(g_C=\mu(C)=17\), and \(q_Q(b)=|b|^2\). The quotient map is onto because the evaluation of the first coordinate at \(i=4\bmod17\) is onto. At cap five and \(\gamma=3/2\) every nonzero projected word has residual squared radius at most four, below \(17/\gamma^2\). The minimum is five and all eight shortest words have two occupied halves, whereas the pure first half costs at least seventeen. The replay compares the affine fibers with direct membership enumeration. [Finite replay](../code/experiments/schur_fiber_radius.py)

The test also admits unbounded \(\rho\). Let \(m=4^j\), \(n=2^{2^j}\), and take an ideal \(A\) of degree \(m\) with its canonical integral unimodular metric and \(\mu(A)=\Theta(m)\), available by the class count. Extend it to degree \(n\). All upper nodes split orthogonally into copies of the same lower ideal, and \(g=1\). At cap \(B=\mu(A)\) every nonzero projected word has residual radius zero. The terminal shell has size at most \(3^m+1\) by packing. Thus the stated test succeeds with \(\rho=\Theta(\log^2 n)\). This example also admits exact subfield descent. [Existence and input size of the terminal ideals](IDEAL_CLASS_MINIMUM.md)

There is also a growing family where the Schur decoder must use mixed fibers. Choose a nontrivial class with the same canonical unimodular terminal ideal \(A\) of degree \(m\) and \(\mu_A=\Theta(m)\). In the next field of degree \(2m\), with \(\eta=\zeta^2\), put
\[
       H=4\lceil\sqrt m\rceil,\qquad I_*=(H-\zeta)A O_K
\]
in the coefficient metric. Use the indicated coefficient chart. A vector \((H-\zeta)(u+\zeta v)\) has even and odd parts \(Hu-\eta v,\ Hv-u\). Hence \(Q=A\), \(C=(H^2-\eta)A\), and the quotient metric is canonical. Multiplication by \(H-\zeta\) on the coefficient space has singular values in \([H-1,H+1]\). A single child minimizer \(u\in A\) gives an incumbent of exact squared length \((H^2+1)\mu_A\). Therefore
\[
 (H-1)^2\mu_A\le\mu(I_*)\le (H^2+1)\mu_A ,
 \qquad \mu(C)\ge(H^2-1)^2\mu_A>\mu(I_*).
\]
Both pure block lattices have minimum \(\mu(C)\), by scalar rotation. Every parent minimizer consequently occupies both blocks. The determinant scale of \(I_*\) is between \((H-1)^2\) and \((H+1)^2\), giving \(\mu(I_*)/g_{I_*}=\Theta(m)\).

All nonzero affine fibers through the true minimum pass the decoder test with \(\gamma=3/2\). Indeed \(g_C\ge(H^2-1)^2\) and \(\mu(I_*)\le (H^2+1)m\le4(H^2-1)^2/9\), using the unimodular bound \(\mu_A\le m\). The quotient list size is at most \((1+2\sqrt{H^2+1})^m\) by packing. The gluing index \([A:C]=H^{2m}+1\) follows from the cyclotomic polynomial of \(\eta\). The class of \(I_*\) is nonprincipal because extension in this dyadic tower is injective on ideal classes of odd order. [Class-group injection](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

Extend \(I_*\) orthogonally up the tower to a root degree \(n\). In the extended power basis each upper child is an orthogonal copy of its next lower ideal, so nonzero projections through the root minimum have residual radius zero on these edges. For \(m=4^j\) and \(n=2^{2^j\lceil\sqrt j\rceil}\) in sufficiently large degrees, one has \(m\log m=O(\log^2 n)\), \(m=\Theta(\log^2 n/\log\log n)\). The whole test therefore succeeds on nonprincipal inputs with this growing normalized minimum, while the indispensable mixed step occurs at growing dimension \(2m\) and its gluing index is superpolynomial in \(n\). The displayed flag is also available from Gram and action alone on a written basis beginning with any primitive vector of \(C\). Such a vector stays primitive in the root because the successive lower-field intersections are saturated. Dividing by it to recover rational orbit coordinates preserves all the specified block subspaces down to degree \(m\). Multiplication by \(H-\zeta\) also supplies a different ideal chart for the same inputs.

## A lower bound on every full list of projections

Consider any balanced tree of real restrictions and orthogonal quotients of lattices, always using the restricted metrics on the first halves and the actual quotient metrics on the second halves. The splitting spaces may be adaptive and need not respect a scalar action. Suppose every node at a reached depth is required to materialize its own unshifted list through the root minimum. At any such depth of dimension \(r\), at least one list contains at least
\[
                         (\rho/r)^{r/2}
\]
points. For the lattice exact sequence the covolume of the parent equals the product of the two covolumes, by lifting a basis of the quotient. Hence \(g_P^2=g_Cg_Q\) for equal-dimensional children. Some dimension-\(r\) node consequently has scale at most the root scale \(g\). A ball of radius \(\sqrt{\mu}/2\) in its span contains a cube of side \(\sqrt{\mu/r}\). Some translate contains at least its volume divided by the node covolume in lattice points, by averaging over a fundamental domain. Subtract any one of these points from all of them. Their distinct differences lie in the unshifted ball through \(\mu\), proving the bound.

If \(\rho\ge8m\), choose a reached dyadic dimension between \(\rho/8\) and \(\rho/4\). Such a level exists since \(\rho\le n\) by Minkowski's bound. The output of that node alone is at least \(2^{\rho/8}\). Thus a scheme explicitly listing all zero-centered subquotient balls at the root cap cannot handle normalized minima growing faster than \(m+\log^2 n\) in quasipolynomial time. The lower bound applies before any tests on affine lifts. It leaves open methods that find a single projected word without listing the rejected words.
