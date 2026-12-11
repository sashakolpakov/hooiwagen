# Finding hidden integer track flags from the section Gram

Let \(R=\mathbb Z[\zeta_{2n}]\), with \(n\) dyadic, \(K=\mathbb Q(\zeta_{2n})\), and \(q_0(z)=\operatorname{av}|z|^2\) the squared norm of the ordinary power coefficients. Suppose a written integral chart identifies the original lattice with a full-rank submodule \(L\subset R^r\), with known membership and inverse to the original basis. Its physical objective is \(q(x)=\operatorname{av}_\nu x_\nu^*G_\nu x_\nu\) for a positive Hermitian \(G\) over \(K\). Every chart with \(r\) independent integral equivariant readings supplies these data by integer normal forms and trace duality. In the universal section given by one nonzero equation in \(r+1\) tracks, deleting any coordinate with nonzero coefficient in the equation gives such a chart. Solve the equation over \(K\) for the deleted coordinate, retain its exact contribution to the metric, and check its integrality on lifting. [All-input construction and word transfer](UNIVERSAL_CYCLOTOMIC_CUBE_SECTIONS_AND_THE_COST_OF_SHORTEST_WORD_SEARCH.md)

At squared cap \(U>0\) consider the following property. In some integral unimodular basis of the **track space** \(\mathbb Z^r\), the positive Hermitian form at each embedding has the expansion
\[
       \sum_{j=1}^r d_{j,\nu}
          \left|t_j+\sum_{k>j}\gamma_{jk,\nu}t_k\right|^2,
       \qquad d_{j,\nu}\ge U/B .
\]
The same integer basis is used at all embeddings. The Schur pivots \(d_{j,\nu}\) and upper triangular entries may vary freely with the place. Take \(B\ge1\) an integer. The following classical algorithm lists the complete original ball through \(U\) whenever this property holds, without receiving the basis. On any input it either certifies and completes a search or reports that its test was inconclusive. The flag decision alone costs polynomial bit time at fixed \(r\), even for binary-large budgets. Including the full ball search, the bit cost is \(n^{O_r(B)}\operatorname{poly}_r(\beta,\log(2+U),\operatorname{bits}(U),\operatorname{bits}(B))\) for \(n\ge2\), with \(\beta\) the written data length. In particular \(B=O(\log(2n))\) gives strict quasipolynomial time. This extends [the search for rank-two directions](FLAT_DIRECTIONS_IN_A_PAIR_OF_NATIVE_ANCHORS_AND_HIDDEN_SHEARED_BINARY_GLUE.md) to arbitrary caps and fixed ranks. The earlier binary-direction enumeration can also return all of its passing directions; here only one usable sequence is required.

## Why an arbitrary good choice can be continued

At each step the remaining variations of track coordinates form the span over \(R\) of an ordinary saturated lattice in \(\mathbb Z^r\). Use an integral basis for it, with columns \(V\) and \(h\) remaining tracks. Thus the restricted metric has matrix \(H=V^t G V\). Initially \(V=I_r\). In the hypothesized successful coordinates take the largest index \(j\) for which \(t_j\) is nonzero on this span. In the expansion for \(q\), all \(t_k\) with \(k>j\) vanish identically there. The restriction of \(t_j\) is consequently a nonzero ordinary integral row \(p\in\mathbb Z^{1\times h}\) satisfying
\[
                  pH_\nu^{-1}p^t\le B/U\quad\hbox{for every }\nu.       \tag{1}
\]
Indeed the \(j\)-th summand alone bounds \(d_{j,\nu}|p z|^2\) for every complex \(z\) in that span. This argument works for **every** rational track subspace encountered, including kernels of rows that differ from all the hidden coordinate rows. This is what permits a greedy search without enumerating flags.

## Acquiring a row

For real rows, the quadratic form of the complex inverse in (1) is \(D_\nu=\operatorname{Re}(H_\nu^{-1})\), a real symmetric positive matrix. Compute rational \(h\times h\) matrices \(C_\nu\) satisfying
\[
         D_\nu/2\preceq C_\nu^t C_\nu\preceq2D_\nu .
\]
For example approximate a real Cholesky factor of each \(D_\nu\) to the required additive precision. Upper bounds of polynomial bit length for \(\|H_\nu\|\) and \(\|H_\nu^{-1}\|\) follow from the sums of absolute power coefficients of the written entries of \(H,H^{-1}\), with the factor \(h\) for operator norm. They give lower bounds for the smallest eigenvalues of \(D_\nu\) as well. Cholesky pivots, inverse pivots and the factor approximation therefore take polynomial precision at fixed \(h\). The approximation is only used to propose a row.

Among the \(O(nh)\) rational rows of the \(C_\nu\), take \(h\) rows with the largest absolute determinant and stack them into a matrix \(M\). It is nonsingular. Trying all \(h\)-subsets costs \(n^{O(r)}\) at fixed rank. By Cramer's rule every candidate row is an ordinary linear combination of the selected rows with all coefficients of magnitude at most one. For any real \(v\) this gives
\[
   \max_\nu\|C_\nu v\|^2 \le h^2\|Mv\|^2,\qquad
   \|Mv\|^2\le h\max_\nu\|C_\nu v\|^2.
\]
Write \(A(v)=\|Mv\|^2\) and \(F(v)=\max_\nu v^tD_\nu v\). The comparisons imply \(F(v)\le2h^2 A(v)\) and \(A(v)\le2hF(v)\). Compute \(\mu_A=\min_{0\ne v\in\mathbb Z^h} A(v)\) by exact ordinary SVP in dimension \(h\le r\). A minimizer of \(F\) on nonzero integer vectors exists by coercivity. Comparing it with a shortest vector for \(A\) shows it belongs to the closed ellipsoid
\[
                           A(v)\le 4h^3\mu_A .
\]
Thus one can find a row meeting the **exact** threshold in (1) whenever it is feasible, even at equality. List the ellipsoid using residues modulo an integer \(k>4h^{3/2}\). In a fixed residue class two different points are at distance at least \(k\sqrt{\mu_A}\) in this metric, strictly greater than the diameter. An exact CVP at zero in each class therefore lists all points through the stated boundary. The \(k^h\) calls depend only on the rank. The norms, targets and lattice bases in these fixed-dimensional SVP and CVP calls are rational and have polynomial binary cost. [Exact ordinary lattice algorithms](https://doi.org/10.1137/100811970)

Discard zero and test each remaining row at \(U v^tH_\nu^{-1}v\le B\) for every place. Total nonnegativity of \(B-Uv^tH^{-1}v\) is equivalent to positive semidefiniteness of its rational trace multiplication form. If no row passes, (1) is infeasible. Otherwise retain any passing row, dividing by the gcd of its entries. It is then primitive and still passes. Choose an integral vector \(u\) with \(v^tu=1\), and an integral basis \(P\) for \(\ker v^t\) in \(\mathbb Z^h\). Then \((u,P)\) is unimodular. Replace \(V\) by \(VP\). This computes at most \(r\) rows before any affine value search. Candidate coordinates have polynomial bit length by the determinant bound for the rational Gram \(M^tM\), its inverse and any coordinate-vector incumbent. Integer completion and exact restricted metric computation iterate a fixed number of times.

The operation decides the existence of the hidden flag. A good flag supplies a row at each step for every sequence of prior passing choices, by the restriction argument. Conversely, on success the chosen rows and unimodular completions provide an adapted integer basis, reading its coordinates from last to first. At a given stage, fixing \(v^tz=y\) leaves minimum local squared energy \(|y|^2/(v^tH_\nu^{-1}v)\) over the complex track variables. Hence the corresponding Schur pivot in that basis is the reciprocal of the measured local dual norm and is at least \(U/B\). Failure certifies absence of a flag at this threshold in the tested chart. It gives no emptiness certificate for the original lattice ball.

## Completing all physical fibers

At a node write the possible enclosing-track words as \(x=x_0+Vz\), \(z\in R^h\), with an integral \(x_0\). The original submodule is imposed at the leaves. The continuous minimizer on this affine space is \(z_*=-H^{-1}V^tGx_0\) over \(K\); completing squares leaves the nonnegative perpendicular energy \(q(x_0+Vz_*)\). For every physical word of energy at most \(U\), the exact dual row test gives
\[
       q_0\bigl(v^tz-v^tz_*\bigr)
       \le \max_\nu(v^tH_\nu^{-1}v)\,
               \operatorname{av}_\nu (z-z_*)_\nu^*H_\nu(z-z_*)_\nu
       \le B.
\]
Enumerate all coefficient vectors \(y\in R\) in this closed ball about the rational field center \(v^tz_*\). Round its coefficients to the nearest integers \(b_i\). For an integer coefficient \(y_i\ne b_i\), its integer distance \(|y_i-b_i|\) is at most four times its squared distance from the original center coefficient. Thus a signed-coordinate increment list of length at most \(4B\), including padding, covers all candidates even at half-integer ties. Filter by the exact squared radius. For each retained \(y\), the entire enclosing fiber has \(z=uy+Pz'\), \(z'\in R^{h-1}\). At a leaf test actual integral membership, inverse coordinates, nonzero status and the original metric. All false calls and centers have the same bound, and multiplying the branch bounds over \(h\le r\) gives the claimed clock. A finite, possibly very large index \([R^r:L]\) never multiplies it.

The test also suffices if the favorable flag is known to exist only at the unknown squared minimum \(\mu\). Clear the grade denominator, scale \(U\) in the same units, and obtain a binary integer upper bound from any nonzero original word. The same hidden basis passes at every positive integer \(U\le\mu\). Bisect for the first positive integer at which the operation either lists a word **or** reports inconclusive; a certified empty ball advances the lower endpoint, either other outcome reduces the upper endpoint. Starting with zero and the incumbent, this converges to \(\mu\) on the promise because all queries below \(\mu\) certify empty and every query above it either returns a word or is inconclusive. Run the operation at the final upper endpoint. On arbitrary inputs a completed nonempty list there still certifies a shortest word by its exact least grade; an inconclusive result gives no unrestricted answer. This search takes polynomially many iterations in the grade bit length.

## Scope of the criterion

The condition can hold even when the integral shear hidden in a tested chart is arbitrarily tall and the source has exponential index. The rank-two graph family in the linked note, including its varying positive weight, passes with \(B=22\) in one chart from the written dual-row bank. More generally any bank of enclosing charts can run this procedure with its complete acquisition cost.

The determinant limits this particular strategy. In a full-rank enclosing chart \(\det G_\nu=\prod_j d_{j,\nu}\). The squared normalized determinant of the enclosing \(R^r\) is \((\operatorname{GM}_\nu\det G_\nu)^{1/r}\), and passing at \(\mu\) makes it at least \(\mu/B\). Passing to the actual finite-index source multiplies that scale by \([R^r:L]^{2/(rn)}\). Consequently \(\mu/g(L)\le B\), in every such enclosing chart with the transported original metric. There are canonical unary classes of [linear normalized minimum](../../IDEAL_CLASS_MINIMUM.md). Taking a fixed number of equal orthogonal copies preserves the ratio. Arbitrarily accurate relative representation also preserves it within the two relative metric factors. These inputs require a different reason why a coupled tensor section can be searched cheaply.
