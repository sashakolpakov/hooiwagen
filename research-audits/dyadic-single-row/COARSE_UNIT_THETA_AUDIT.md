# What a coarse unit average determines about a specified graph

Let \(R=\mathbb Z[X]/(X^n+1)\) with \(n\) dyadic, \(Q\ge4\) a power of two, \(A=R/QR\), \(\pi=1+X\), and \(h=n\log_2 Q\). Write \(N_b(H)\) for the number of integer pairs of total squared coefficient norm \(b\) in the graph \(y=Hx\bmod QR\) of a unit \(H\). The trace-norm error estimate is correct. Requiring a residue permutation gives a sharper, explicitly priced interval. Two slopes with identical coarse data at every depth \(\ell\le n\) already have different answers at grade two.

## The operator estimate

Use counting measure on \(A\). Put \(v_i(a)=\#\{x\equiv a:\|x\|^2=i\}\), \(U_Hf(a)=f(Ha)\), \(G_\ell=1+\pi^\ell A\), and \(P=|G_\ell|^{-1}\sum_{g\in G_\ell}U_g\), where \(1\le\ell\le h\). The orthogonal map \(U_H\) commutes with the orthogonal projection \(P\). For \(V=[v_0,\ldots,v_b]\), \(W=(I-P)V\), \(E=W^*W\) and \(J_{ij}=\mathbf1_{i+j=b}\), write
\[
 C_b(H)=\sum_{i+j=b}\langle Pv_i,U_HPv_j\rangle,\qquad
 N_b(H)-C_b(H)=\operatorname{tr}(U_H W J W^*).
\]
The center is the mean over \(HG_\ell\). Polar decomposition of \(W\) shows that \(WJW^*\) and \(E^{1/2}JE^{1/2}\) have the same nonzero eigenvalues, including multiplicities, also for singular \(E\). Hence
\[
 |N_b(H)-C_b(H)|\le\|E^{1/2}JE^{1/2}\|_*.
\]
Over **all** real orthogonal maps of the residual space the right side is the exact maximum. Take the sign of \(WJW^*\) on its nonzero eigenspaces and extend orthogonally on its kernel. The maximizing map need not be a residue permutation or commute with multiplication by units.

Over the complex numbers, write \(\Pi_\chi\) for the character projections of \(G_\ell\) and \(T=WJW^*\). Only the diagonal character blocks of \(T\) enter the trace against a commuting map. For \(H\in G_\ell\), the action on each block is scalar, giving the exact residual \(\sum_\chi\chi(H)\operatorname{tr}(\Pi_\chi T)\), with characters defined by this action. This identity does not price the full character sum.

## A shallow prefix cannot detect the first possible shell

Because \(2R=\pi^nR\), \(U_HP=P\) whenever \(H=1\bmod2R\) and \(\ell\le n\). Thus \(C_b(H)\) and \(E\) are identical for **every** such slope at these depths. This includes \(\ell=O(\log^2 n)\) at large \(n\). For \(n\ge4\), compare
\[
 H_0=1,\qquad H_1=1+(Q/2)(X-X^{-1}).
\]
Both are units congruent to one mod two. The second has three distinct nonzero coefficients modulo \(Q\). At grade two both tracks must be signed coordinate vectors. A zero track would force the other into \(QR\), of first positive grade \(Q^2\). A pair of signed coordinate vectors satisfies the congruence precisely when their ratio is \(H\bmod Q\). Thus \(N_2(H_0)=2n\) and \(N_2(H_1)=0\). Every certified interval based solely on the common data must contain both counts. The written multiplier itself decides this grade by a signed-monomial test. Exact computation of the prefix mean costs \(2^\ell\operatorname{poly}(n,B,\log Q)\) through cap \(B\), charging the **numerical** cap. The conditional-theta algorithm also prices certain deeper prefixes near signed monomial multiples. [Conditional theta derivation](CONDITIONAL_SLOPE_THETA.md)

## The sharp interval after relaxing the unit to orbitwise bijections

Suppose \(Q>2\sqrt B\) and \(0<b\le B\). Reduction mod \(QR\) is injective on the ball through \(B\), by the triangle inequality. Give each residue the grade of its unique lift through \(B\), and label all other residues by \(\infty\). Each \(G_\ell\)-orbit \(O\) is mapped bijectively to \(HO\). For the labels in source and target orbits write \(s_i,t_i\) for their populations, including \(\infty\), and \(d=|O|\). Both population sums equal \(d\). Over **all** bijections between this pair of orbits, the minimum and maximum grade-\(b\) match counts are
\[
 L_O=\max\bigl(0,\max_{0\le i\le b}(s_i+t_{b-i}-d)\bigr),
 \qquad U_O=\sum_{i=0}^b\min(s_i,t_{b-i}).
\]
For the maximum, pair each contributing grade with its unique complementary grade as far as possible. For the minimum, form the bipartite graph of **zero-cost** pairings, obtained from the complete bipartite graph by deleting each rectangle \(i\times(b-i)\). Subsets containing two distinct source labels have the entire target as their neighborhood, as do subsets containing a source label without a deleted rectangle. The maximum Hall deficiency therefore comes from a single contributing label or the empty subset and equals \(L_O\). A maximum zero-cost matching extends to a bijection with exactly \(L_O\) positive-cost pairs. Summing the endpoints over the orbits gives sharp endpoints for the relaxation. A single unit must simultaneously realize its action on every orbit and can have a narrower range.

For \(v_\pi(a)=j<h\), the orbit is \(a+\pi^k A\), \(k=\min(h,j+\ell)\). There are at most \(2^{\ell-1}\) orbits per valuation and one zero singleton. Each finite-grade population is a coefficient of the affine unary theta series of that coset, and the \(\infty\) population follows by subtraction. The endpoint computation hence costs \(2^\ell\operatorname{poly}(n,B,\log Q)\) bit operations by the cited repeated-root recurrence. No orbit is expanded to its individual residues. In the shallow canonical regime \(HO=O\) on every orbit, so these sharper endpoints still cannot separate the grade-two examples.

For a simpler cap let \(K_i\) count grade \(i\) in \(\mathbb Z^n\). Each track fixes its partner residue. The zero track cannot contribute for \(0<b\le B\). Consequently
\[
 N_b(H)\le\sum_{i=1}^{b-1}\min(K_i,K_{b-i})
 \le 2\sum_{i=0}^{\lfloor b/2\rfloor}K_i .
\]
The same cap applies to every unit completion and to its mean. All \(K_i\) come from the degree-\(B\) truncation of \((\sum_{a\in\mathbb Z}Z^{a^2})^n\) in \(\operatorname{poly}(n,B)\) bit operations. When \(H=1\bmod2R\), every graph word has \(\|x\|^2\equiv\|y\|^2\bmod4\). Consequently one may delete all parity-incompatible entries from \(J\) **before** computing the projected center and error. Their actual contribution is zero even at a depth at which the subgroup average alone need not preserve this coordinatewise parity. The independent frozen four-slope check obtains a grade-four gain already from this deletion and gives the exact grade-two center. [Finite check and protocol](conditional-residual-check/AUDIT.md)

## Size of the improvement on even grades

For each fixed \(m\ge2\), take \(b=B=2m\), a fixed dyadic \(Q>4\sqrt b\), and let dyadic \(n\) tend to infinity. At any \(1\le\ell\le n\), the nuclear error bound can exceed the simpler permutation cap by a factor of order at least \(\sqrt m\) in this successive-limits construction.

Indeed, for \(0<\|x\|^2\le b\), normalized Parseval and arithmetic-geometric mean give \(2^{v_\pi(x)}\le |N(x)|\le b^{n/2}\). Its orbit has size \(2^{h-\ell-v_\pi(x)}\ge Q^n/(2^\ell b^{n/2})>2^n\). For \(i>0\), averaging the indicator \(v_i\) on these orbits thus gives \(\|Pv_i\|^2\le 2^{-n}K_i^2\). Discard the two indices \(0,b\) in the residual since \(v_0\) is fixed and \(v_b\) is paired only with \(v_0\). On the remaining indices put \(D=\operatorname{diag}(K_i)\). Distinct grade supports are disjoint, and the positive matrix \(D^{-1/2}V^*PV D^{-1/2}\) has trace at most \(2^{-n}\sum_i K_i=o(1)\). Hence \((1-o(1))D\preceq E\preceq D\).

Factoring the nuclear matrix as \(E^{1/2}D^{-1/2}(D^{1/2}JD^{1/2})D^{-1/2}E^{1/2}\) now gives envelope \((1+o(1))\sum_{i=1}^{2m-1}\sqrt{K_iK_{2m-i}}\), since the outer factors have all singular values \(1+o(1)\). For fixed \(i\), the vectors with \(i\) signed unit entries give \(K_i\sim (2n)^i/i!\). Every remaining vector has fewer occupied sites and contributes to a lower-order term. Hence \(\sum_{i=1}^{2m-1}\min(K_i,K_{2m-i})\sim K_m\). For \(0\le t\le\sqrt m/2\) the limiting square of the ratio \(\sqrt{K_{m+t}K_{m-t}}/K_m\) is
\[
 \prod_{j=1}^t\frac{m+1-j}{m+j}\ \ge\ (1-2t/m)^t\ \ge\ 1-2t^2/m\ \ge\ 1/2.
\]
Even after retaining only the parity-compatible even \(t\) in the pairing matrix, there are \(\Omega(\sqrt m)\) such terms as \(m\) varies. The identity graph actually has \(N_{2m}=K_m\), since a match at this cap forces equality of the two physical words. The comparison takes \(n\) sufficiently large **for each fixed \(m\)**. It distinguishes the two error estimates and leaves the pointwise shell problem for general supplied slopes open.

## Independent check of the full-conductor repair

The subsequent [shell-correlation note](TARGET_SHELL_CORRELATION.md) changes the observation by adjoining additive characters at the full modulus. Its moment formula is valid for nonunits too: the pullback \(z_i(a)=v_i(Sa)\) has fibers of size \(2^d\) over \(\pi^d A\), where \(d=\min(v_\pi(S),h)\). A character moment vanishes unless its frequency lies in the image of the transpose multiplication map; otherwise it is \(2^d\) times an ideal-restricted character-weighted unary theta coefficient. The repeated-root recursion prices this coefficient. An arbitrary common enlarged orthogonal projection gives a residual decomposition without needing to commute with the multiplier. Exact cyclotomic arithmetic in the stated implementation charges the numerical modulus \(q\), as well as the numerical energy cap \(B\).

This repair defeats the grade-two example as a limitation on the enlarged observations. A single coordinate-frequency character distinguishes the two unit-shell projections unless the multiplier is a signed monomial. Because both full indicator norms squared are \(2n\), any strictly positive projected distance makes the upper correlation bound strictly smaller than \(2n\). Exact shell multiplicity is a multiple of \(2n\), so it must be zero. An exponentially small normalized difference is sufficient here when its sign can be certified at the charged cost. A small projected mass alone therefore does not establish failure.

The note's larger-shell control addresses precisely that issue. On the proved mixed parent graphs with \(q=2n\) and squared minimum \(\Omega(n^2)\), take \(i=n/2-1\). Its coefficient-shell indicator and its unit pullback are supported on the unit additive coset, of size \(q^n/2\). Both have squared norm \(K_i=\exp(\Theta(n))\), and their true correlation is zero. Restricted additive characters are orthogonal after phase duplicates are identified. The coarse unit-orbit space contributes \(2^{\ell-1}\) of those modes. Hence any \(M\) extra modes, even chosen using the target, capture squared norm at most
\[
 \frac{(2^{\ell-1}+M)K_i^2}{q^n/2}=o(1)
 \quad\text{if }2^\ell+M=\exp(o(n\log n)).
\]
Granting the whole unit sector separately only strengthens the observations. The resulting residual upper endpoint for this bidegree remains \(K_i-o(1)\), far above \(2n\). Unlike grade two, arbitrary precision and signed-orbit rounding cannot certify its emptiness through this estimate. This is a limitation on the specified projection-plus-residual calculation. It does not exclude arithmetic constraints on actual multipliers, dense sums evaluated implicitly, or other processing of the input and probes.
