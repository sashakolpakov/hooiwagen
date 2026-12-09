# Mixed precision for exact dyadic glue prices

Alexander Kolpakov

Consider one physical pricing arm of \(E\)-degree \(m\) and ordinary dimension \(d_0\). Its lattice, or affine lattice, maps into a finite glue group. Let \(C\) be the **actual image of its direction lattice** and keep the affine offset separately. Each signed price uses a written \(O_E\)-linear reading \(\ell_i\) modulo \(M_i=2^{D_i}\). Write \(g_M(u)=\min_{z\in\mathbb Z}(u-Mz)^2\). A full orbit price sums this function over the \(m\) coefficient positions at the two known shifts \(+a_i,-a_i\). Set \(c_i=2\) for these two shifted terms, or \(c_i=1\) when one shifted term suffices, absorbing any common multiplicity in its weight. All weights and shifts are rational. [Adaptive glue-orbit prices](ADAPTIVE_GLUE_ORBIT_PRICES.md) · [Signed-price identity and physical nonzero guards](GLUE_CHARACTER_LP_AUDIT.md#8-converting-negative-prices-to-positive-quadratic-terms)

## Exact branches and their acquisition

For a negative price, choose \(0\le t_i\le D_i\). The scalar identity \(g_M(u)+g_M(u+M/2)=M^2/8+\tfrac12g_M(2u+M/2)\), iterated \(t\ge1\) times, gives

\[
 -g_M(u)= g_M(u+M/2)+\sum_{j=1}^{t-1}2^{-j}g_M(2^j u)
   -\frac{M^2}{4}(1-2^{-t})-2^{-t}g_M(2^tu+M/2).
\]

For \(u\) equal to an integer reading plus a known shift, the last term is determined by the reading modulo \(2^{D_i-t_i}\). For \(t_i=0\), evaluate the original negative price directly from its full reading, using zero added lanes. For \(t_i=D_i\) the residual is constant without prescribing any reading. Each retained positive term needs one \(O_E\) lane for all coefficient positions, by taking a lift of its prescribed residue and minimizing its positive squared coefficient distance to the written shift.

Let \(h(\mathbf t)\) be the binary logarithm of the joint image order of all residual readings on \(C\). Enumerate its \(2^{h(\mathbf t)}\) elements, add the affine displacement, and impose each resulting tuple by normal form. On each fiber the residual prices and all constants are exact. With \(p\) lanes for the originally positive prices, the remaining affine CVP has ordinary rank at most
\[
                 d_0+m\left(p+\sum_{i:\lambda_i<0}c_i t_i\right).
\]
If physical zero is forbidden, an auxiliary-only vector cannot be accepted. A feasible physical incumbent bounds \(q(x)\) because the original prices are bounded. Clear denominators in separating \(E\)-linear physical coordinates. Every affordable nonzero word has some nonzero coordinate with a polynomially bounded \(\pi\)-valuation, by its norm and the inverse Gram bound. Guess that coordinate and its first nonzero dyadic digit. Each guard is one affine pullback and preserves the rank. Empty physical domains are detected by normal form. Thus a polynomial factor pays all guards, unsuccessful fibers, and exact witness verification. The minimum and all ties as a set of physical minimizers are preserved. An ordinary optimization call returns one such word.

For a deterministic affine solver with bound \(2^{\gamma d}\operatorname{poly}(\mathrm{bits})\), fix a rational upper constant \(\gamma\). The exponent to optimize here is **image log-order plus ordinary rank cost**,
\[
 h(\mathbf t)+\gamma\left[d_0+mp+m\sum_{i:\lambda_i<0}c_i t_i\right].
\]
For another priced rank penalty one may choose its own linear weight. To minimize this expression introduce a ground element \((i,j)\) for each negative feature and \(1\le j\le D_i\), representing \(\ell_i\bmod 2^j\). For a selected set \(S\) compute \(f(S)=\log_2|\mathrm{im}(\ell_{ij}:(i,j)\in S)|\) by normal form. This integer set function is submodular because it equals the joint binary entropy of the readings of a uniform element of \(C\), since every image fiber has the same size. Minimize
\[
                    f(S)-\gamma m\sum_{(i,j)\in S}c_i .
\]
Adding all lower precisions of any selected feature leaves \(f\) unchanged and increases the savings. A downward-closed minimizer defines the residual precisions \(D_i-t_i\), including the empty prefix. The optimization is deterministic polynomial time in the bit input and \(\sum D_i\). A positive feature may also be given a single ground element for its full reading with saving \(\gamma m c_i\), allowing enumeration in place of its original lanes. This optimizes the stated additive exponent within this family of constructions. The exponent can still be large on a given arm. [Schrijver's submodular minimization algorithm](https://doi.org/10.1006/jctb.2000.1989) · [Deterministic single-exponential CVP](https://epubs.siam.org/doi/10.1137/100811970)

**Ordinary CVP versus a rank budget.** In the usual single-exponential CVP bound one can take \(\gamma\ge1\). Naming one more residual bit of a negative reading increases its joint image log-order by at most \(m\), even after conditioning on all other named readings. It removes \(c_i\ge1\) lanes, saving at least \(\gamma m\) in the exponent. Thus \(t_i=0\) for **every negative price** is always an optimum for this ordinary cost model. This argument holds with any fixed choices for the positive features. Naming a positive feature may reveal \(mD_i\) bits for a saving of just \(\gamma m c_i\), so the positive-feature choice can still matter.

A different guarantee applies when affine children have a ring-rank budget. Fix \(H,P>0\). Let \(p_{\rm tot}\) count all added lanes, including retained positive features. Use savings per lane \(H/P\) in the same submodular minimization, giving an exact minimum of \(h+(H/P)p_{\rm tot}\). If any choice has \(h\le H\) and \(p_{\rm tot}\le P\), the returned choice has \(h\le2H\) and \(p_{\rm tot}\le2P\). An optimum strictly greater than \(2H\) certifies that the original budgets are infeasible. For \(H=O(\log^2 N)\) and fixed \(P\), this acquires the branches in polynomial bit time and needs at most \(2^{2H}\operatorname{poly}(\mathrm{bits})\) affine calls of ring rank at most \(d_0/m+2P\), counting guards and failed fibers. A strict quasipolynomial algorithm for those lower-field calls yields the same price for this bank, even if the best feature choices were unknown. The claim requires a feasible budget pair. With \(P=0\), directly name all features and measure their joint image.

## A faithful negative price can require more than one lane

On \(O_E\cong\mathbb Z^m\) take the single negative unshifted orbit price
\[
                  f(x)=-\sum_{j=1}^m g_M(x_j).
\]
The doubled full signed orbit only changes its scale. Suppose a rational positive definite quadratic form on the physical space plus one auxiliary \(O_E\) lane, with arbitrary rational affine linear lattice constraints projecting onto every physical word, realizes \(q(x)+f(x)\) up to a constant after minimizing over the auxiliary lane. An integral section of the projection and completion of squares give a physical affine quadratic plus \(\operatorname{dist}(a+Tx,\Lambda)^2\) in an arbitrary Euclidean metric on the auxiliary kernel span. The distance term is bounded. Along integer rays the quadratic and linear parts must therefore coincide with those of \(q\), and the distance term is \(M\)-periodic on the physical grid. Enlarge the auxiliary lattice to \(\Lambda'=\Lambda+MT\mathbb Z^m\). Rationality gives a lattice, and this enlargement leaves the squared distances unchanged because it minimizes over the identical values at \(x+Mz\).

The induced map from \((\mathbb Z/M)^m\) into \((M^{-1}\Lambda')/\Lambda'\) is injective because a nonzero kernel would translate the unique minimizing label of \(f\) to a second one. The auxiliary rank is at most \(m\). Consequently it is exactly \(m\) and the labels sample the entire translated \(M\)-torsion grid. Write \(\rho\) for the covering radius of \(\Lambda'\). The grid approaches a lattice point and a deep hole within \(\rho/M\), so the range of its squared distances is at least \((1-2/M)\rho^2\). At a minimizing grid point, add either sign of \(v/M\) for a shortest nonzero \(v\in\Lambda'\). Both shifts give a different label from the minimum because \(v\) is primitive. Averaging the two lifted squared lengths bounds the first gap by \(\|v\|^2/M^2\le4\rho^2/M^2\).

For \(M>2\) this gives a gap-to-range ratio at most \(4/(M^2-2M)\). The prescribed price has range \(mM^2/4\) and first gap \(M-1\) at its unique antipode. The two are incompatible whenever
\[
                            (M-1)(M-2)>mM .
\]
This includes dyadic \(M\ge2m+4\) and allows arbitrary positive definite cross terms in the proposed lift.

The same test applies to a fixed bounded replacement price claimed to preserve one minimizer for **every** rational affine physical center and scale. For each neighboring pair \(x,x+e_j\), use a sufficiently large scalar physical metric and move its center across their midpoint. In a neighborhood of the midpoint only the two sites can win. The switching location determines their price difference, even if ties may be broken arbitrarily. All such differences determine the price up to a constant. A construction adapted to one particular center and incumbent need not have this property.
