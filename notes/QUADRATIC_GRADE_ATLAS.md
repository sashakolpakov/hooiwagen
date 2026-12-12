# Affine cells from the polar ranks of the grade equations

An input-computed conductor cut gives an affine integer section with the original prime equation imposed. The surviving profile specifies exact squared coefficient grades \(e_j\) on \(h\) disjoint active lanes. After imposing the lane parities, express the physical parity vector in the remaining integer lattice parameters modulo two. Each grade modulo four gives one quadratic over \(\mathbb F_2\). Indeed, \(x_i^2\bmod 4\) is the ordinary parity digit \(x_i\bmod 2\), interpreted in \(\{0,1\}\). The second bit of its sum is the second elementary symmetric polynomial of the parities. This gives a system of quadratics in the actual affine section, including the section's congruence index. [Integral flag](AFFINE_RESIDUAL_CARRY_SEARCH.md)

The decomposition below offers a way to change the homogeneous lattice before compiling later flags. Exact prefix tests on one already compiled flag have a separate price. [Fixed-flag Walsh gates](MOD_FOUR_GRADE_MOMENTS.md)

## Find an affine cover without listing modular solutions

Consider \(h\) quadratic equations over a prime field \(\mathbb F_q\). Reduce their polar forms by row operations. A combination with zero polar is affine as a function on this field. Apply the affine equations, drop inconsistent branches, and recompute on the actual affine domain.

If the minimum rank of a nonzero combination of the remaining polar forms is at most \(2h+1\), split into cosets of that combination's radical. There are at most \(q^{2h+1}\). On each coset the combination becomes affine. Applying it drops the number of quadratic constraints by at least one. The combinations and the radicals are computed on the written equations, so no hidden support or favorable direction is selected. The total work to acquire the cells is \(q^{O(h^2)}\operatorname{poly}(D,\log q)\) in dimension \(D\).

Otherwise let \(\rho\) be the minimum nonzero polar rank. Restriction to an affine slice of codimension \(c\) can decrease this rank by at most \(2c\). Character orthogonality and quadratic differencing lower-bound the number of common zeros on a slice of dimension \(r\) by
\[
   q^{r-h}\left(1-(q^h-1)q^{-(\rho-2c)/2}\right).
\]
For the bound on one quadratic character sum, square its magnitude and difference the two arguments. The sum on the inner variable is zero unless the difference lies in the polar radical. In particular the lower bound is positive when \(\rho\ge 2h+2c\). At a stopped branch, \(\rho\ge 2h+2\), so every affine hyperplane meets its modular zero set. The set spans the stopped affine domain.

The output is a disjoint cover by affine cells. Each cell is the affine hull of the modular solutions it contains. A cell without residual quadratics is exact. The high-rank cells contain their entire modular affine hull and carry the stronger codimension certificate above. Taking the affine hull of the union gives every affine equation on the modular zero set. In a binary cover, greedily merge any two parallel cells. Their union is another affine cell, and the modular points still span it. This merge changes neither the union nor the exactness of a pair of exact cells. The stronger codimension guarantee belongs to each original high-rank cell.

To lift a cell, in the old lattice parameters take the row HNF of integer representatives of its linear directions together with \(qI\), and translate by its affine base. The resulting affine lattice is measured in the original metric. Parallel translations reuse the same homogeneous flag. This is useful when the lifted cell count and the total flag cost are affordable. The gate's smaller modular volume by itself gives no bound on physical search time.

## Price each cell's necessary metric before compiling a flag

The cells have codimension \(O(h^2)\). Every low-rank split costs at most \(2h+1\) directions at current equation count \(h\), and every resulting affine equation consumes one original equation. Coalescing only decreases codimension. Write the common physical energy on the real parameter space as \(Q_0+(z-c)^{\mathsf T}G(z-c)\), with \(G\) positive definite. For a cell \(Az=a\bmod q\), take any integral representative \(R\) of its independent rows, with \(k=O(h^2)\). Since the rows are independent modulo \(q\), the projected metric is positive definite. Minimizing real energy under \(Rz=t\) gives
\[
   Q_0+(t-Rc)^{\mathsf T}(RG^{-1}R^{\mathsf T})^{-1}(t-Rc).
\]
The actual possible \(t\) occupy the \(k\)-dimensional lattice coset \(R\mathbb Z^D\cap(a+q\mathbb Z^k)\), computed by HNF. Price its closest point to \(Rc\) in the displayed metric. If the lower bound exceeds the written cap, reject the entire cell. The same calculation works on every intermediate radical coset. Fixed-dimensional integer convex feasibility or exact CVP prices every such projection in \(2^{\operatorname{poly}(h)}\operatorname{poly}(\text{input bits})\), with the additional \(q^{O(h^2)}\) catalogue cost. Thus all projection failures and all poor branch choices can be charged without compiling a full geometric flag for each cell. A surviving cell still requires a physical continuation.

## All-precision obstruction on wide uncut lanes

Suppose the physical restrictions are the \(h\) squared coefficient grades and the original native equation modulo the odd prime \(p\). Every lane has even width at least \(m\). Consider \(c\) written affine probes with row rank \(c\) at the auxiliary prime. At two require compatibility with the lane-sum parities. At \(p\) also require first-precision compatibility with native membership. If
\[
                            m\ge 3h+2c+3 ,
\]
then arbitrary prescribed probe values compatible in this sense have a common grade lift through every prime-power precision. CRT can combine different local lifts. These modular statements give no physical size bound on the resulting lift.

At an odd prime \(q\), a nontrivial combination of the lane-grade polars has rank at least \(m\) before the probes. At \(q=p\) the native row imposes at most one additional affine condition. At the other primes the native lattice reduces surjectively. On the resulting affine domain the minimum rank is at least \(m-2(c+1)\). If the native row at \(p\) is independent of the other rows, impose it through the chosen auxiliary precision, using the same integer row. If dependent, the compatible affine probes already enforce it modulo \(p\).

Here the minimum rank \(\rho\) is at least \(2h+2\). On the affine slice of dimension \(r\) there are at least \((1-1/q)q^{r-h}\) common grade solutions. The number of points at which the grade Jacobian loses rank is at most \((q^h-1)q^{r-\rho}\). Indeed a nonzero combination has an affine zero-gradient locus of codimension \(\rho\) or has no zero gradient. Therefore at least one common grade solution is smooth. Solve the lifted affine probes using their unit pivots, then Hensel-lift the smooth grade solution.

At two, on the even-parity direction space of one lane, the polar of the second grade bit is its ordinary dot product. Its sole radical direction is the all-ones vector, since the width is even. Its rank is the width minus two. After the probes the minimum rank is thus at least \(m-2-2c\). The lower bound above guarantees at least \(2^{D-2h-c-1}\) physical parity vectors satisfying all grades modulo four and the probe parities.

For a prospective parity vector let \(O_j\) and \(E_j\) indicate its odd and even sites in lane \(j\), respectively. For any nonzero combination of the \(O_j\), requiring that combination equal a given element of the probe row span fixes all parity digits on at least one lane. The same holds for the \(E_j\). The count of bad parity vectors is strictly below \(2^{D-m+h+c+1}\). The width condition leaves a parity \(x_0\) for which both collections of indicators are independent modulo the probe rows.

Write \(x=x_0+2v\), with the parity vector represented by zero and one. Divide the lane equations by four to get
\[
  \langle x_{0,j},v_j\rangle+\sum_i v_{j,i}^2
                      =\frac{e_j-q(x_{0,j})}{4}.
\]
Modulo two the left side as a function is the \(E_j\) reading. This gives one simultaneous solution with the next probe bits. The formal derivative modulo two is instead the \(O_j\) reading. Those derivatives together with the probes have full row rank, so Hensel lifts this simultaneous system in \(v\) to every higher precision.

This obstruction also applies when the first \(c\) independent primitive probe rows are chosen adaptively. Every transcript whose prescribed values satisfy the initial affine compatibility checks remains locally feasible at all precisions. Genuine proper sections or constraints on the full integer metric can change the rank and defeat the obstruction.

## Finite replay

The replay checks the affine decomposition and coalescing against exhaustive Boolean solutions on 280 small systems. It independently verifies every physical output on \((n,p,\omega)=(16,47809,21588)\) through the input cap eight. The modulo-four atlas excludes 56 of 214 parity-compatible sections and decreases their summed modular volume from 971,972 to 109,674. Independent matching audits all 32 native first-shell words. [Replay](../code/experiments/quadratic_grade_atlas.py)

| Continuation | Affine origins | Distinct flags compiled per profile, summed | Visits | Candidate leaves |
| --- | ---: | ---: | ---: | ---: |
| Parity flags | 214 | 214 | 7,240 | 91 |
| Atlas cells with homogeneous flag reuse | 3,505 | 218 | 42,223 | 36 |
| Coalesced atlas with projected cap test | 804 | 804 | 10,711 | 36 |

The coalesced catalogue has 806 cells before the cap test. The finite projection uses the larger coset \(a+2\mathbb Z^k\) and ordinary exact LDL traversal, capped at 250 search nodes per cell. It rejects two cells and takes 5,852 projection visits with no unresolved cases. Without the prefilter the coalesced walk visits 10,713 nodes. The stand-alone affine catalogue raises work on this input despite lowering the candidate leaf count. This explicit prefilter is distinct from the fixed-dimensional algorithm used in the stated bit-complexity bound.
