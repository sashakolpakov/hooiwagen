# Full-depth electrical responses on rounded sign cubes

Take a genuine zero-rounded block-sign chart. Expand its \(s\) independently selectable signs as a binary prefix tree with \(N=2^s\) physical leaves. In the notation below a leaf \(f\) is genuine exactly when its named, integer raw mismatch \(\Delta_f\) is zero. Add a variable leaf shunt \(z+\Delta_f^2\) and positive conductances on the tree edges. Optional boundary electrodes can couple to known physical bit marks. The expanded tree is a specification of this Dirichlet-to-Neumann response. Building its exponentially many vertices is not assumed affordable. The squared-prefix moment operator is analyzed separately. [Squared-prefix response](SIGNED_PREFIX_CUBE_LIMITS.md) · [Actual empty cubes](SCHUR_DIFFERENCE_CUBE_LIMIT.md) · [An occupied cube with a failed signed fit](SIGNED_RAW_CUBE_UNCERTAINTY.md)

## What the complete boundary response preserves

Retain all leaf vertices and every written boundary port, and eliminate the other vertices with their original positive conductances. The static terminal matrix has block form
\[
                          L_0=\begin{pmatrix}C&B^{\mathsf T}\\B&K\end{pmatrix}
                           \succeq0 ,
\]
where the first block is over the ports. Put \(D=\operatorname{diag}(\Delta_f^2)\). For regular \(z\) the full response, with no interior levels retained, is
\[
                         \Lambda(z)=C-B^{\mathsf T}(D+K+zI)^{-1}B .        \tag{1}
\]
Kron elimination here is an energy minimization with no signed pivot. In particular \(K\succeq0\). Bounding the energy of the extension that sets every eliminated vertex to zero shows \(K\preceq\kappa I\) when the total original edge conductance incident to any single leaf is at most \(\kappa\), assuming the leaves have no direct interleaf edges. This includes the prefix tree and the optional pilot edges below.

Take \(0<\kappa\le1/8\) and \(z=-1/2\). The negative inertia of the interior block \(D+K-\tfrac12 I\) is **exactly** the number of genuine leaves. The zero diagonal values of \(D\) give eigenvalues of \(D+K\) in \([0,\kappa]\), and all others are at least one, by the min–max inequalities.

The outer response nevertheless satisfies
\[
                  \Lambda(-1/2)\succeq (1-8\kappa/3)C\succeq0.          \tag{2}
\]
Indeed positive semidefiniteness of \(L_0\) gives \(\|Bu\|^2\le\kappa u^{\mathsf T}Cu\) for every port vector \(u\), by Cauchy–Schwarz for that block form. The resolvent at \(-1/2\) has operator norm at most \(8/3\). This proves (2), for every boundary port dimension. Thus the response sign can fail on a chart with a unique genuine leaf even after exact elimination through all levels. A signed elimination that also keeps the inertia of its eliminated block recovers the genuine count. Its cost needs a separate argument.

## A moving pole can detect genuine leaves

For a connected passive network with its boundary retained, Kron reduction has \(B_{ij}\le0\) and \(K_{ij}\le0\) for \(i\ne j\). Each component of the interleaf adjacency induced by \(K\) touches a boundary through \(B\). To see the signs, eliminate one static vertex at a time. Eliminating a positive pivot replaces off-diagonals by their old values minus a product of two nonpositive entries divided by that positive pivot. The same replacement preserves paths through the removed vertex, which gives the connectivity assertion.

If a component contains a genuine leaf, its least eigenvalue \(\lambda\) of \(D+K\) is at most \(\kappa\), by testing the unit vector on that leaf. A corresponding eigenvector is strictly positive on its component, by shifting to an irreducible nonnegative matrix. Since \(B\) is nonpositive and touches the component, this eigenvector couples to a boundary. In the spectral expansion of (1), residues at the shared eigenvalue are sums of signed outer products of the same sign and cannot cancel. Hence there is a visible pole in \(z\in[-\kappa,0]\). If no genuine leaf exists then every eigenvalue is at least one, so there is no such pole. This is detection by the rational function, rather than by its sign at one fixed test. No inexpensive pole finder follows from the claim.

## Exponential rational degree after full elimination

For a regular depth-\(s\) binary prefix tree with uniform conductance at each depth, take just its root as boundary. The static root-to-leaf coupling has the form \(B=-b\mathbf1\), where \(b=C/N>0\) follows from symmetry and the zero row sums of the static Laplacian. At raw target zero, the antipodal sign change is a graph automorphism. Work in the antipodal-even subspace of the leaf vectors, with one normalized coordinate per sign pair. The root coupling there is \(-\sqrt2 b\mathbf1\).

Take an actual empty sign chart with \(4\sum_i q(w_i)<\mu\), for example the scale-one empty chart used in the earlier dense obstruction. The norm condition implies that all distinct physical leaves have distinct raw scores even modulo the native prime, since their squared difference is at most \(4\sum_i q(w_i)\). At target zero the squared raw scores are consequently distinct between different antipodal pairs, and their integer gaps are at least one.

Write \(m=N/2\). Choose a dyadic leaf edge scale with \(\kappa\le1/(8m)\), using \(O(s)\) bits. The even-space matrix \(D+K\) has exactly one eigenvalue in each interval \([D_{ii},D_{ii}+\kappa]\), again by min–max. If \(u\) is a unit eigenvector for that eigenvalue, the eigenvector equation off its distinguished coordinate gives
\[
                               \|u_{\ne i}\|\le \kappa/(1-\kappa).
\]
Consequently \(|u_i|\ge\sqrt{1-(\kappa/(1-\kappa))^2}\), and the magnitude of the sum of the other coordinates is at most \(\sqrt{m-1}\kappa/(1-\kappa)\). The latter is strictly smaller than the former. Every even eigenvector couples to the root. All \(m=2^{s-1}\) distinct poles survive the full-depth scalar response, so its reduced denominator has exactly that degree. This is an obstruction to writing an exact low-degree rational response. It gives no lower bound for evaluating it at one stated value and precision.

## A safe positive-frequency readout from a priced response

Collapse the guard with a small positive \(z\). Write \(\Pi_0\) for the coordinate projector onto the genuine leaves. Resolvent comparison and the integer squared gap give
\[
              \|z(D+K+zI)^{-1}-\Pi_0\|_{\mathrm{op}}
                  \le z+\kappa/z .                                    \tag{3}
\]
The comparison to \(z(D+zI)^{-1}\) costs at most \(\kappa/z\) since both resolvents have norm at most \(1/z\). The latter diagonal matrix equals one on true coordinates and is at most \(z\) on the rest.

Use the root as the constant mark. For any written Boolean leaf marks \(\phi_j(f)\), add pilot port \(j\) with edges of conductance \(\tau\) to the leaves with \(\phi_j(f)=1\). In the retained static matrix the pilot rows of the leaf coupling are \(-\tau\phi_j\), the tree contribution to the root row is \(-b\mathbf1\), and the added conductance matrix on leaves is diagonal. The new pilot diagonal entries of \(C\) are \(\tau\sum_f\phi_j(f)\), which are known directly for physical sign bits and their monomials on a cube. Put these scaling constants in the invertible diagonal \(A_0=\operatorname{diag}(b,\tau,\ldots,\tau)\), and let \(\Phi\) have rows \((1,\phi_1(f),\ldots)\). The normalized boundary reading is
\[
                 z A_0^{-1}(C-\Lambda(z))A_0^{-1}.
\]
By (3), its difference from the integer matrix \(\Phi^{\mathsf T}\Pi_0\Phi\) has operator norm at most \(N k(z+\kappa/z)\), with \(k\) the number of marks including the constant. Choosing \(z=1/(64Nk)\), and tree and pilot conductances with \(\kappa\le z^2\), puts this error below \(1/16\). The prescribed precision on the unnormalized response still uses \(O(s+\log k)\) bits because the prescribed conductances and \(b=C/N\) have that bit height. If an algorithm prices this response to enough accuracy, entrywise rounding returns exact genuine counts and same-word second moments. If there is one genuine leaf, the first row for the literal sign bits returns all its signs. If there are several genuine leaves, the matrix is their actual covariance and can be used with separately included higher marks.

With degree-\((d+1)\) Boolean monomial pilots the same response can recover a sparse whole support. Let \(G_d=\sum_{\mathrm{true}}\Phi_d(f)\Phi_d(f)^{\mathsf T}\) for degree-\(d\) monomials. The marked matrices \(H_i=\sum_{\mathrm{true}}x_i(f)\Phi_d(f)\Phi_d(f)^{\mathsf T}\) are entries of the degree-\((d+1)\) Gram, by moving \(x_i\) to one monomial factor. If \(\operatorname{rank}G_{d+1}=\operatorname{rank}G_d\), the space of degree-\(d\) evaluations on the true support is closed under multiplying by each \(x_i\). It contains the constant, so it is the full function space of that support. In this case choose a principal independent block of \(G_d\) and restrict the corresponding \(H_i\) to it. The operators \(G_d^{-1}H_i\) in that basis are simultaneously conjugate to the diagonal bit operators on the true support. Split successively into their zero and one eigenspaces to recover every distinct physical sign pattern. Failure of flatness gives a measured lower bound on the genuine support from the rank, rather than a recovered point.

Flatness is guaranteed if the true support has fewer than \(2^{d+1}\) points. Any nonzero linear relation on distinct degree-\(d\) Boolean evaluation vectors must have at least that many nonzero coefficients. At \(d=0\) it needs at least two. Otherwise choose a coordinate varying among the nonzero coefficients. Testing on that coordinate and its complement times every degree-\((d-1)\) monomial gives two nonzero relations on disjoint sides. Apply induction to both. Thus for quasipolynomial-sized genuine supports there is a quasipolynomial-size set of known marks giving complete readout, conditional on the same response oracle. This is a positive interface conditional on evaluation. It does not price the dense tree itself, and it survives an exponential exact rational denominator because only a single specified positive value is needed.

## Exact finite check

At \((n,p,\omega)=(8,113,35)\) and grade five, the monomial positions \((1,3,5,6,7)\) give the same 32 paths in the actual scale-one overflow. The named raw carry 113 has one genuine leaf. Independent enumeration finds no nonzero native word below grade five. At \(z=-1/2\), exact elimination of the depth-five tree has one negative interior pivot, and its root response is strictly positive. The reduced symbolic denominators have degrees 16 at the symmetric raw carry zero and 32 at carry 113. A separate positive response with one root and five bit electrodes recovers the signs \((1,-1,1,1,-1)\) of the unique genuine leaf. The largest unrounded same-word Gram entry error is less than \(2.178\cdot10^{-5}\). This finite audit expands the whole tree and uses exact rational arithmetic. [Replay](../code/experiments/electrical_response_cube_limits.py)
