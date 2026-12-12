# Preparing labels from energy-weighted stride windows

Let \(z\) be the integer parameter of a tower progression. Suppose projected rows give lists of its possible residues and joint physical costs constrain the choices across those lists. A polynomial constructed from the input can vanish on every affordable \(z\) in a specified interval. Its integer roots give the labels to complete. The cost uses the written residue lists and the interpolation degree. The number of tuples in the Cartesian product of the lists can be exponential. [Obtaining stride lists from physical windows](NATIVE_AFFINE_PATH_SEARCH.md)

## Independent bases and physical probabilities

Choose pairwise coprime integer bases \(b_i\ge2\), with positive depths \(e_i\). A list at depth \(j\le e_i\) consists of distinct residues modulo \(b_i^j\). Include their ancestors. For a target integer \(z\), its indicators \(x_{ijr}\) at each depth record the unique residue it matches. A list with omitted alternatives has either zero or one marked residue. Translate all lists along with \(z\) before pricing an interval centered away from zero.

Overlapping original strides can be split into coprime bases and their powers, charging any factorization used. For example, project allowed residues onto prime powers, keep distinct residues at each depth and link their one-hot variables to the original list choices. The projections can admit extra combinations. Every original target still has its own eligible one-hot point. A prime-power digit shared by several original constraints is a single depth in this construction. An alternative uses a direct congruence index and an LCM payoff. [Unweighted construction](NATIVE_AFFINE_PATH_SEARCH.md#combining-strides-before-branching)

Give an input-derived bounded rational polytope \(\mathcal P\) containing the indicators of every target under consideration. It enforces \(x_{ijr}\ge0\) and \(\sum_r x_{ijr}\le1\) at each depth. One may add linear inequalities on expected row costs, obtained by charging a true physical budget, along with parent-child consistency in each residue tree. Additional variables can represent shared list choices. All their acquisition and optimization costs enter the running time. Infeasibility certifies the targeted class empty.

Use rational bounds \(0<l_i\le w_i=\log_2 b_i\le u_i\). Integer bit lengths give coarse rational bounds, or certified log intervals give tighter ones. Put \(q_i=l_i^2/u_i\), \(A=\sum_i e_i u_i\), and solve
\[
 H=\min_{x\in\mathcal P}\sum_{i,j,r}q_i x_{ijr}^2,\qquad
 \theta_{ijr}=(l_i/u_i)(x_0)_{ijr}
\]
at a minimizing point \(x_0\). This is a rational convex quadratic program. At a minimizing point the gradient pairs nonnegatively with each feasible \(x-x_0\). Because all entries are nonnegative and \(l_i\le w_i\le u_i\), it follows that
\[
   \sum_{i,j,r} w_i\theta_{ijr}x_{ijr}\ge H,\qquad
   \sum_{i,j,r} w_i\theta_{ijr}^2\le H,\qquad
   \sum_r\theta_{ijr}\le1.
\]
For an explicit rational polytope the optimization has polynomial bit complexity. A rational optimality certificate consists of a feasible point and a normal-cone representation of its negative gradient using tight inequality and equality normals. All subsequent inequalities can use the rational \(H\). [Kozlov, Tarasov and Khachiyan, convex quadratic programming](https://www.mathnet.ru/php/archive.phtml?jrnid=zvmmf&option_lang=eng&paperid=5189&wshow=paper)

## Building the integer polynomial

Take \(k=\lceil16(A+1)\rceil\) coefficients and degree at most \(k-1\). At each tree node \(v=(i,j,r)\) give that residue the multiplicity \(m_v=\lfloor k\theta_{ijr}\rfloor\). On any desired path collection,
\[
   \sum_{v\ {\rm matched}}w_i m_v\ge kH-A.
\]
The floors lose at most one unit per marked depth. A missing branch receives no further contribution.

Start with the full integer lattice of coefficient vectors of \(F\). At the root for base \(b=b_i\), set \(F_0(Y)=F(Y)\). At a node of depth \(j\), canonical representative \(r\), let \(s\) be the sum of multiplicities on the path to that node. The lattice already ensures integrality of
\[
         F_v(Y)=b^{-s}F(r+b^jY).
\]
For a child with digit \(a\in[0,b)\) and multiplicity \(m\), impose
\[
       b^{m-t}\ \bigm|\ F_v^{[t]}(a),\qquad 0\le t<m,
\]
where the Hasse derivative \(F_v^{[t]}(a)\) is the coefficient of \(Y^t\) in \(F_v(a+Y)\). Since the coefficient at degree \(t\) in \(F_v(a+bY)\) has the additional factor \(b^t\), the child polynomial \(b^{-m}F_v(a+bY)\) is integral. It has the displayed node form with representative \(r+b^j a\) and path sum \(s+m\). Each condition is an integer linear congruence on a basis of the current lattice. Its index cost is at most its modulus, so the whole child costs at most \(b^{m(m+1)/2}\). This construction uses composite bases as well. Integer normal forms compute the actual lattice, including dependencies among conditions.

At an integer \(z\) in a matched residue the path gives \(b_i^{s_i}\mid F(z)\). Pairwise coprimality gives the product over \(i\). In particular every target is either a root or has \(|F(z)|\ge2^{kH-A}\). The unweighted coefficient lattice has binary log-index at most
\[
       \frac12\sum_v w_i m_v(m_v+1)
             \ \le\ \frac12(k^2H+kA).
\]
This bound sums costs over all listed nodes while the payoff sums along just the target paths.

## Radius, extraction and preparation

For \(H\ge2\) take \(T=2^{\lfloor H\rfloor-2}\). A smaller positive integer radius also works. Multiply coefficient \(j\) by \(T^j\). The binary log determinant of the resulting \(k\)-dimensional lattice is at most
\[
   k(k-1)\log_2(T)/2+(k^2H+kA)/2 .
\]
Ordinary \(3/4\)-LLL gives a nonzero vector of length at most \(2^{(k-1)/4}\) times the \(k\)-th root of that determinant. Divide its entries by their known coordinate scales to obtain \(F\). For \(|z|\le T\), Cauchy–Schwarz bounds \(|F(z)|\) by \(\sqrt{k}\) times the reduced vector length. The resulting binary log upper bound is
\[
  (k-1)\log_2(T)/2+(kH+A)/2+(k-1)/4+\tfrac12\log_2 k .
\]
Its gap below \(kH-A\) is at least
\[
 H/2+3(k-1)/4-3A/2-\tfrac12\log_2 k>0
\]
for the stated \(k\). Hence every target in the interval is an integer root. Factor \(F\) over the rationals, retain its integer roots in the interval, and test their original lists and costs. There are at most \(k-1\) roots. An empty root list certifies that the interval contains no target in the admitted class.

For another radius one may use the measured reduced-vector length and exact divisibility bound. A failed shortness comparison leaves the interval unresolved. Coefficient, factor and modulus lengths are polynomial in the written tree size, \(k\), \(A\) and \(\log(1+T)\) for ordinary bit-length log bounds. This follows from the index bound, the Hasse formulas and HNF coefficient bounds. Polynomial reduction and univariate rational factorization cost polynomial time in those sizes. Unwritten trees, the production of \(\mathcal P\), and original-lattice completion of retained labels must be charged. A wider physical search of length \(L\) can use translated intervals of radius \(T\) at the cost of every reached interval. A shift of the center may require recomputing the eligibility polytope or its costs.

For a single root list, choose a uniform list index before comparing completed energies, and attach a certified cheapest completion or a fixed fallback for an absent lift. Each listed distinct winning label then has probability at least \(1/(k-1)\) when present. A menu of intervals also pays for the weight put on each interval. Computing all finite completions permits combining duplicate outputs into a pure state as in the [tower preparation](STATE_PREPARATION.md#pricing-the-opposite-child-before-choosing-a-residue). The original minimum must occur in a covered interval and in the one-hot class used for its interpolation.

## A lower bound on the collision objective from physical energy

The following sufficient condition applies to an explicitly acquired set of parallel-line tests. Suppose each depth reading included in this bound has known integral affine levels \(n_{ir}\) of a physical affine normal \(N_i\), with distinct levels separated by at least one. Here \(i\) indexes the paid readings, including their depth weights \(q_i\). Assume the true target chooses exactly one of their alternatives. If several levels induce the same residue, keep split variables on levels and aggregate them for the interpolation. Squaring the sum of nonnegative variables dominates the sum of their squares. One can also use a subset of such readings for the physical bound, since the other collision terms are nonnegative.

Let \(y\) be the minimum-energy real point of the current affine flag, \(E_0=q(y)\), and \(G\) its positive definite metric on the tangent coordinates. The residual budget for \(x-y\) is \(B-E_0\). Compute a rational \(\Lambda\) satisfying \(\sum_i q_i N_i^\mathsf T N_i\preceq \Lambda G\) on that tangent, using the linear parts of the normals. Add the valid linear inequality
\[
 \sum_{i,r}q_i x_{ir}(n_{ir}-N_i(y))^2\le S,\qquad S=\Lambda(B-E_0)
\]
to the eligibility relaxation. For a row distribution write \(V_i=\sum_r x_{ir}(n_{ir}-N_i(y))^2\). For two independent draws \(X,X'\) of its level, \(1-\|x_i\|_2^2=\Pr(X\ne X')\le\mathbb E(X-X')^2\le2V_i\). Consequently, with \(W=\sum_iq_i\),
\[
        H\ge W-2S.
\]
A second bound works for larger \(S\). At least half the row probability lies in distance \(\sqrt{2V_i}\) of its center, an interval containing at most \(1+2\sqrt{2V_i}\) integers. For \(V_i=0\) the row is deterministic. Cauchy–Schwarz and then Jensen's inequality for the convex function \(v\mapsto(1+2\sqrt{2v})^{-1}\) give
\[
        H\ \ge\ \frac{W}{4(1+2\sqrt{2S/W})}.
\]
These criteria depend on the actual normals, inherited metric and remaining energy. Supplying many lists alone does not bound \(\Lambda\).

### A cut or a measured increase in the projected energy

Suppose only \(S_0<S\) is small enough for the radius required. Use the same eligibility inequality with \(S_0\) to recover every target whose actual weighted sum is at most \(S_0\). Put \(C=\sum_i q_i\|N_i|_{\rm tangent}\|_{G^{-1}}^2\). Normals constant on the flag give their fixed level. If a true point exceeds \(S_0\), some nonconstant normal at its actual level satisfies
\[
   \Delta_i=\frac{(n_{ir}-N_i(y))^2}
                    {\|N_i|_{\rm tangent}\|_{G^{-1}}^2}> S_0/C .
\]
Otherwise multiplying the opposite inequalities by \(q_i\|N_i|_{\rm tangent}\|_{G^{-1}}^2\) would give total at most \(S_0\). Branch on each explicitly listed individual equality that passes this test. Each child has minimum real energy precisely \(E_0+\Delta_i\), by orthogonal projection to one affine hyperplane. Intersect the original integral flag by HNF, discarding empty children. This uses a sum of individual option counts per round. In a recursion with such a priced cover at each reached node, if \(S_0/C\ge\delta>0\) throughout, the number of energy-increasing edges per path is at most \(B/\delta\). Real flags must be updated in every child, including any newly pinned or restarted scalar coordinates. If there are at most \(K\) individual branches per node, this gives \((1+K)^{O(1+B/\delta)}\) nodes, with actual interpolations, row acquisition and residual completions charged separately. The cutoff supplies a class-level cost bound when \(B/\delta\) and the other parameters are favorable.

For the native squared coefficient norm, a relative increment suffices. Suppose \(S_0/C\ge\eta(B-E_0)\) at the relevant nodes for \(0<\eta<1\). After \(j\) energy-increasing edges the residual is at most \(B(1-\eta)^j\). Once it is strictly below \(1/4\), every affordable integer word must be the coordinatewise nearest integer vector to \(y\). Compute and verify this candidate directly. With \(j>\log(4B)/[-\log(1-\eta)]\), no further branch is needed. For \(B=O(n)\), an inverse-polylogarithmic relative increment on a covered path thus gives a polylogarithmic depth on that path. In a general rational metric with physical integer coordinates the same rounding applies when \((B-E_0)\max_i(G_{\rm full}^{-1})_{ii}<1/4\). Charge its actual logarithmic size when using this depth estimate.

For state preparation one may use a bounded-depth computation. At each node choose one of the interpolation and high-increment options uniformly, padding to \(1+K\) slots. On the interpolation branch choose one of \(k-1\) root slots uniformly, including empty slots, and complete the selected label. If a true minimum follows \(b\) high-increment choices before a successful interpolation, this single-path source puts at least \(1/[(1+K)^{b+1}(k-1)]\) on its energy. Count all unused slots as misses and bound the computation time on every sampled branch. The estimate only needs one winning path within the supplied depth budget. A final coordinate-rounding leaf has no root-slot cost.

The subset of physically priced depth readings can also be chosen from the input. For \(T\ge1\) integral, put \(h_0=\lceil\log_2 T\rceil+2\). For a subset \(J\) write \(g_i=\|N_i|_{\rm tangent}\|_{G^{-1}}^2\), \(W_J=\sum_{i\in J}q_i\), and \(C_J=\sum_{i\in J}q_i g_i\). Discard constant readings after recording their confirmed levels, or include their contributions at zero \(g_i\). If \(W_J>h_0\), use \(S_0=(W_J-h_0)/2\). Then \(H\ge h_0\) on the low-innovation class and the complement gives an increment greater than \((W_J-h_0)/(2C_J)\). The best such increment over all subsets with \(C_J>0\) is attained on a prefix sorted by increasing \(g_i\). Indeed, at an optimum with ratio \(\rho=(W_J-h_0)/C_J\), maximize \(\sum_{i\in J}q_i(1-\rho g_i)-h_0\), whose best value is zero. Include all strictly positive terms, exclude all negative terms, and take enough ties for a nonzero denominator. If constant readings alone have weight at least \(h_0\), interpolation already covers the entire class. Ancestors of selected depth readings can remain in their trees with zero multiplicity. This optimization requires that each retained reading comes with the stated distinct integral physical levels and can be used separately in the cost relaxation.

## Keeping long periodic windows as states

For a different acquisition regime, the indicator of \(z\bmod d\in R\) is a sum of single-residue indicators, or one minus the sum on its complement. Start with the indicator of all integers and multiply by the cheaper representation at each stride. A product of two single congruences is zero if their residues disagree modulo the gcd. Otherwise it is a single congruence modulo the LCM. Combine coefficients of identical terms after each intersection. The number of distinct intermediate signed terms and the operations producing them are charged. This method works with arbitrary overlapping moduli and can still take exponential time.

Each signed term has an exact prefix count on a scalar interval by integer division. Adding those counts and bisecting gives rank and unrank for the exact joint projected labels. One can choose the window and the uniform rank without knowing the original minimum. Finite counts concern the projected conditions. Obtaining a physical word for a selected rank needs the original completion price.

For physical parallel tests, there is another compression when the normals span small rank. On the affine preimage lattice, an actual reading \(Y_i\) satisfies \(Y_i=c_i+s_i Z\bmod p\), where \(Z\) is the common scalar. A nonvertical primitive integer direction \((a_i,b_i)\) has first-coordinate lattice step \(d_i=|a_i|p/\gcd(p,b_i-s_i a_i)\). Vertical lines pin \(Z\). Use the physical normal \(a_iY_i-b_iZ\) and enumerate actual allowed levels only on a minimum-weight independent basis of their restrictions, with weights \(\log K_i\) for \(K_i\) listed levels. The product of the \(K_i\) on this basis is the trial count. Rational dependence and one affine origin determine all other levels. Intersect the original lattice with them. Its true scalar step \(d_{\rm phys}\) is the gcd of \(Z\) on the resulting homogeneous kernel. Every \(d_i\) divides this step, including the case of a pinned scalar with \(d_{\rm phys}=0\). Check the surviving scalar progression and its original completions. Rank and cost at this stage are input-dependent.

The [weighted interpolation replay](../code/experiments/weighted_stride_interpolation.py) checks ordinary flat Hasse conditions with input row weights and an energy-loss knapsack on a constructed system of affine quadratic readings. Its independent CRT enumeration verifies the resulting solution list. This example demonstrates soft agreement in a synthetic window. A separate [stride-state replay](../code/experiments/stride_window_state.py) uses input-generated native two-dimensional projections, signed CRT prefix counts and physical completions. The nested-tree proof and the physical energy recursion above are analytic guarantees on their stated input classes. A bound covering an unrestricted winning native tower path remains open.
