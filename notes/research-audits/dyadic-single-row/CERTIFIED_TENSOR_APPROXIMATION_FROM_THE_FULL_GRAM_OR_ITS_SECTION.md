# Certifying a shortest word using tensor approximations from the original Gram

Write the ambient ordinary tensor as \(P=(\mathbb Z^2)^{\otimes h}\), of dimension \(N=2^h\). Write \(\mu(H)\) for the least nonzero squared length of the full lattice in metric \(H\). We give two deterministic classical procedures. The first uses a full Gram on written tensor coordinates, with arbitrary unknown positive binary factor shapes. The second only sees an integral embedding and the Gram restricted to the original source. In each case the output certificate compares every protected word in its original metric.

The algorithmic input used below is the complete list of a translated ball for a **written** product of positive rational binary Grams. At numerical squared cap \(L\mu(H)\) its cost is \((2N)^{O((L+1)^\nu)}\operatorname{poly}(\beta)\), with \(\nu=\log 2/\log(3/2)\). This includes all ties, arbitrary rational centers and exact membership filtering. Its centered proof also gives multiplicativity of the squared minimum. All binary factors in calls to this solver are constructed explicitly. [Complete translated binary-product balls](COMPLETE_TRANSLATED_LISTS_IN_PRODUCTS_OF_BINARY_LATTICES.md)

## Recovering a comparable product on a full lattice

Suppose the full lattice is given in a written integral tensor basis with positive rational Gram \(G\). Fix a rational bound \(K\ge1\). If some real binary product \(P_0=\otimes_i F_i\) satisfies \(aP_0\preceq G\preceq bP_0\) for positive scalars with \(b/a\le K\), the following procedure certifies the exact minimum and returns every first. The factors, their scales and their Gauss-reduced bases may all be unknown. The ordinary tensor axes must be available. One may also try a priced bank of original basis changes.

Normalize the unknown factors to trace one. Form the rational matrices \(M_i=\operatorname{Tr}_{-i}G/\operatorname{Tr}G\), where the partial trace sums two-by-two blocks over all common complementary indices. Partial trace preserves positive order, and the complementary factor traces multiply. Applying the scalar trace inequalities as well gives \(M_i/K\preceq F_i\preceq K M_i\) in this normalization. Compute a rational lower triangular matrix \(W_i\) with
\[
 I\preceq W_i^{-1} M_i W_i^{-t}\preceq4I.
\]
Indeed take the unit triangular part of its rational LDL decomposition and multiply its columns by powers of two rounding the square roots of the two positive pivots downwards. The unknown transformed factor now has eigenvalues between \(1/K\) and \(4K\).

Put \(\delta=1/(8h)\), with the one-dimensional ambient case handled directly. In each of three symmetric entries try a rational grid of step \(\delta/(4K)\) covering \([-4K,4K]\), including one step beyond its boundaries. Skip nonpositive matrices. On the trial nearest the transformed true factor the operator error is at most \(\delta/K\), hence the relative error in positive order is at most \(\delta\). Undo the congruence using \(W_i\) and take the product \(H\). On one trial the ratio between the largest and smallest generalized eigenvalues of \(G\) relative to \(H\) is at most
\[
 K\bigl((1+\delta)/(1-\delta)\bigr)^h<2K .
\]
To see this, take tensor products of the factor bounds and restore the common scalar absorbed during normalization.

On **every** trial form the complete nonzero centered list through \(2K\mu(H)\). Let \(B\) be its cheapest original squared grade. Accept only after verifying the rational positive-semidefinite inequality \(BH\preceq 2K\mu(H)G\). It puts every original point through \(B\) in the list. On the good trial write \(lH\preceq G\preceq uH\) with \(u/l<2K\). Evaluating at an \(H\)-first gives \(\mu(G)\le u\mu(H)\), hence all original firsts lie in the list and the test passes. Their exact grades settle all ties. The trial count is \((O(hK^2))^{3h}\); each list has the preceding bound at \(L=2K\). For fixed \(K\) this gives \(2^{O(\log N\log\log(3N))}\operatorname{poly}(\beta)\), and for \(K=O((\log(2N))^{1/\nu})\) it is strict quasipolynomial. The grid, LDL computations, tests and rational factor products have polynomial written bit cost per trial, with fixed input-height exponent.

For the strict distortion range \(b/a<3/2\) even the grid can be omitted for promised homogeneous search. A tensor which is not a pure product over the rationals has a rank-two singleton flattening. At that split the binary-product ball proof gives squared cost at least \(3\mu(P_0)/2\). Thus each original first is pure, with integral factors after extracting primitive directions. Each such factor has normalized \(F_i\)-grade at most \(b/a\). In comparing its \(M_i\)-grade to \(\mu(M_i)\), the ratio of the two one-mode comparison constants is at most \(b/a\), by the partial-trace inequality before dividing by scalar trace. Each factor is therefore in the computable planar list through \(9\mu(M_i)/4\). Binary reduction and planar packing bound each list size by an absolute constant. Enumerate all products and compare in \(G\) in polynomial time. This shortcut by itself is conditional on the distortion promise.

### Recovering the factor shapes from a proper section

Suppose an integral injection \(E:\mathbb Z^d\to P\) has image span \(V\), and only the original Gram \(G\) on \(\mathbb Z^d\) is written. For each binary mode \(i\) solve the two linear membership conditions
\[
        e_0\otimes w_i\in V,\qquad e_1\otimes w_i\in V
\]
with \(w_i\in\mathbb Q^{N/2}\); the displayed bit denotes mode \(i\). If \(\operatorname{codim}V=c\), the solution space has dimension at least \(N/2-2c\). In particular a nonzero solution in every mode exists whenever \(c<N/4\). Otherwise check all these nullspaces directly. They may contain nonzero witnesses even when the dimension estimate is inconclusive.

For a nonzero witness take the two rational inverse images under \(E\) and compute their two-by-two Gram \(M_i'\) in \(G\). If \(a E^tP_0 E\preceq G\preceq bE^tP_0E\), the restriction of \(E^tP_0E\) to the two input vectors is exactly \(F_i\) times the positive complementary quadratic value at \(w_i\). Hence \(M_i'/\operatorname{tr}M_i'\) supplies the same normalized bounds with \(K=b/a\) as the full partial trace. Use all grid trials from above. On one trial, for some scalar \(\alpha>0\) the full ambient comparison satisfies \(\alpha P_0\preceq H\preceq 2\alpha P_0\), regardless of its restrictions to the input.

For an original rational center \(z\), suppose the optimal eligible squared grade \(B_*\) satisfies \(B_*\le C a\mu(P_0)\), in addition to the two-sided comparison on the section. Search each grid trial around \(Ez\) through \(2C\mu(H)\), filter and invert the actual image \(E\mathbb Z^d\), and check its cheapest grade \(B\) by \(B E^tH E\preceq 2C\mu(H)G\). The good trial has \(B_*E^tH E\preceq 2C\mu(H)G\) since \(\mu(H)\ge\alpha\mu(P_0)\). All original optima appear and the test passes. This separates the distortion \(K\), which sets the number of metric trials, from \(C\), which sets the list cost. The section can have a much larger minimum than the ambient product, so \(C\) remains essential. If the section supplies such binary planes, all factor bases can be unknown.

## Certifying coverage on the actual section

Let \(E:\mathbb Z^d\hookrightarrow P\) be any written injective integer matrix and \(G\) the original positive rational Gram on \(\mathbb Z^d\). For a rational center \(z\in\mathbb Q^d\) one may minimize \((x-z)^tG(x-z)\) over all integral \(x\). In the homogeneous shortest-word problem use \(z=0\) and exclude zero. Let \(B_* \) be the desired optimal squared grade. Define the \(N\) endpoint products
\[
 H_s=\bigotimes_{j=1}^h \begin{pmatrix}1&s_j/2\\ s_j/2&1\end{pmatrix},
 \qquad s_j\in\{1,-1\}.
\]
Each has ambient squared minimum one. In particular these are fixed before the input Gram is seen. The earlier endpoint theorem shows why they cover unknown normalized binary factors that are Gauss-reduced in their written axes. Set each larger diagonal entry to one, which decreases the product in positive order, and expand the product of convex combinations of the two individual endpoints. [Tensor sections with unknown shapes](SEARCHING_TENSOR_SECTIONS_WITH_UNKNOWN_BINARY_SHAPES_AND_A_LATTICE_OF_CENTERS.md)

Fix a rational cap \(C\ge1\) and rational \(0<\epsilon\le1\). The following is a sufficient hypothesis, used only for the guarantee of finding a certificate. Some probability vector \(\theta\) satisfies
\[
 B_*\sum_s\theta_s E^t H_s E\preceq C G. \tag{1}
\]
It includes the case of an unknown single reduced product \(P_0\) with \(l E^tP_0E\preceq G\) and \(B_*\le C l\mu(P_0)\). It permits correlations between the endpoint signs in different modes. Only the restriction to the actual source enters (1).

List every endpoint ball about \(Ez\) at squared cap \(R=(1+\epsilon)C\). Intersect with \(E\mathbb Z^d\), invert \(E\) by integer normal form and use the eligibility rule of the task. Save the cheapest original grade \(B\) and all its ties in the union. With no eligible point report failure, and at grade zero the recovered point is already the unique closest word. Under (1) every original optimum occurs in the union since an average of endpoint energies at that word is at most \(C\) when \(B_*>0\). For \(B_*=0\), its image equals the center.

For \(B>0\) seek a rational probability vector \(p\) satisfying
\[
       \sum_s p_s A_s \preceq R G,\qquad A_s=B E^t H_s E. \tag{2}
\]
Accept only upon exact verification. For every original word of cost at most \(B\), (2) bounds the weighted average of its ambient endpoint energies by \(R\); at least one of its endpoint balls was searched. Thus an accepted output gives the exact optimum and all ties without any assumed promise.

For the bit complexity of finding a witness when (1) holds, use simplex coordinates eliminating the last probability. Set \(g=1/(1+\operatorname{tr}G^{-1})\) and take \(M\ge1\) rational above all the maximum absolute row sums of the symmetric \(A_s\). Every feasible solution to the smaller bound \(C G\) can be mixed toward the uniform vector by weight \(t=\min(1/2,\epsilon Cg/(4M))\). Each new weight is at least \(t/N\), and the operator cost increases by at most \(2tM\). In the first \(N-1\) coordinates the resulting feasible set for (2) contains a Euclidean ball of radius \(\min(t/(2N^2),\epsilon Cg/(8NM))\). Indeed the last-coordinate error is at most \(N\) times the perturbation norm, and the total operator perturbation is at most \(2NM\) times that norm. The outer radius is at most \(N\). Use rational rounded ellipsoid feasibility at these radii. A negative probability or a rational negative direction from symmetric elimination gives an exact separating hyperplane. On expiration return failure. The logarithm of the inverse radius and the written cut sizes have polynomial bounds in the explicit dimension and input bits, including \(\log(1/\epsilon)\). The standard rational ellipsoid algorithm uses polynomial bit work at these bounds. Under (1) the candidate has \(B=B_*\) and the smaller inequality is feasible, so the search succeeds. [Ellipsoid feasibility with a known inner radius](https://www.zib.de/userpage/sagnol/uploads/cvx/chapter5_ellipsoid.pdf)

The full list cost is \(N(2N)^{O((R+1)^\nu)}\operatorname{poly}(\beta)\), in addition to polynomial certificate formation. A fixed \(C\) costs polynomial time. A squared cap \(C=O((\log(2N))^{1/\nu})\) costs \(2^{O(\log^2(2N))}\operatorname{poly}(\beta)\). Accounting in the original field degree uses \(N=n^{O(1)}\), as in the compact fixed-rank section after padding. The scale of the original minimum in (1) can be unknown throughout. A failure reports that the method did not certify the answer at this budget.

### A polynomial clock for fixed distortion on the full tensor

Combine the endpoint certificate with binary reduction to improve the first full-Gram algorithm to polynomial time for **every fixed** distortion bound \(K\). Form its rational one-mode Grams \(M_i\) once. For a binary form \(A\) put \(r_A=\det(A)/\mu(A)^2\). For any positive comparison \(lA\preceq F\preceq uA\), using the extremal generalized eigenvalues \(l,u\) gives \(\det F=lu\det A\) and \(l\mu(A)\le\mu(F)\le u\mu(A)\). Thus \(r_{M_i}/K\le r_{F_i}\le K r_{M_i}\). Call a mode thin if \(r_{M_i}>K^2\); this decision uses its actual rational binary reduction.

In a thin mode take an \(M_i\)-shortest primitive \(u_i\) and an integral complement \(v_i\). Every direction independent of \(u_i\) has \(M_i\)-grade at least \(r_{M_i}\mu(M_i)\), by the squared perpendicular height. Every \(F_i\)-first has \(M_i\)-grade at most \(K\mu(M_i)\). Consequently \(u_i\) is also \(F_i\)-short and the squared perpendicular height of \(v_i\) in \(F_i\) is \(r_{F_i}\mu(F_i)\), with \(r_{F_i}>K\). Perform all these integral thin basis changes at the start. At a thin split let \(G_{00}\) be the block along \(u_i\) and \(G_q=G_{11}-G_{10}G_{00}^{-1}G_{01}\) the quotient block along \(v_i\). Positive order passes to both restriction and quotient, the latter by minimizing over the first real block. If the parent is between \(lP_i\) and \(uP_i\), \(P_i=F_i\otimes P_{\rm tail}\), the two children are bracketed by the same \(l,u\) times \(\mu(F_i)P_{\rm tail}\) and \(r_{F_i}\mu(F_i)P_{\rm tail}\), respectively. Scalar normalizations from earlier splits may be absorbed in \(l,u\). In particular \(\mu(G_q)>\mu(G_{00})\) under the promise. Recursively certify both minima; when both are certified and the strict comparison holds, every first of the parent is a first of \(G_{00}\) with second block zero. In every other case the branch can report failure.

In each remaining mode \(r_{F_i}\le K^3\). In any Gauss basis of \(F_i\) the longer squared length divided by the minimum is at most \(r_{F_i}+1/4\). Hence both members of at least one true reduced basis lie in the computable \(M_i\) ball through \(K(K^3+1/4)\mu(M_i)\). Enumerate all unimodular ordered pairs from that ball, including the true reduced ordering. A planar packing bound gives \(O((1+K)^8)\) choices per mode. At a leaf try all remaining basis combinations, apply the preceding section certificate with \(E=I,z=0,C=K,\epsilon=1\) in the trial coordinates and retain all original firsts upon the first exact certificate. On the true combination, the inherited full-Gram comparison gives (1) at \(C=K\) by evaluating the original metric at a product first. A leaf with no modes left is one-dimensional and is solved directly.

The thin tree has at most \(2N\) nodes. The basis choices per leaf cost \(N^{O(\log(2+K))}\), and the endpoint lists and tests cost \(N^{O((2K+1)^\nu)}\operatorname{poly}(\beta)\). The exponent on \(\beta\) is fixed. Every recursion Gram can be computed directly from the single thin-transformed root Gram by fixing some coordinates at zero and minimizing over other coordinates. The resulting principal-block Schur complements have polynomial bit lengths on all paths. Binary basis transformations, their written products, and the final lifting of zeros and firsts also have polynomial bit cost. Thus the polynomial bound at fixed \(K\) includes all false trials and returns every tie on the promised class. This improvement uses the full tensor coordinate lattice.

## A mixture which works below every single reduced product's comparison bound

Take four cyclotomic tracks of dyadic degree \(n\), in written axes of \(N=4n\). On the first two bits take the equal mixture of the two products with both signs positive and both signs negative. Mix the remaining signs uniformly and independently. For \(X=\begin{pmatrix}0&1\\1&0\end{pmatrix}\) this gives
\[
              G=(I_4+X\otimes X/4)\otimes I_n .
\]
The simultaneous cyclotomic mark on the tracks preserves this metric. With \(E=I\), each endpoint has minimum one, and every coordinate axis has grade one in the average. Thus \(B_*=1\), and (1) holds with \(C=1\).

For a single normalized reduced product giving a comparison at cap \(1+\delta\), clipping its larger diagonals to one and taking the principal four-dimensional slice at zero remaining bits would imply
\[
   (I+aX)\otimes(I+bX)\preceq(1+\delta)(I_4+X\otimes X/4)
\]
for some \(|a|,|b|\le1/2\). Evaluate on the two signs in each \(X\)-eigenbasis. Averaging over one sign shows \(|a|,|b|\le\delta\); averaging the two opposite-sign inequalities gives \(1-ab\le3(1+\delta)/4\). These force \(\delta^2+3\delta/4\ge1/4\), or \(\delta\ge1/4\). The mixture certifies, for example, at \(R=9/8\). This is a separation of two computable comparison tests on an easy marked example. For general marked inputs a compact tensor section is available, but reachability of (1) at an affordable cap does not follow from the representation. [Compact section construction](UNIVERSAL_CYCLOTOMIC_CUBE_SECTIONS_AND_THE_COST_OF_SHORTEST_WORD_SEARCH.md) · [Restrictions on centered reduced-shape searches](RIGIDITY_OF_DYADIC_MARKS_ON_FULL_BINARY_TENSOR_PRODUCTS.md)
