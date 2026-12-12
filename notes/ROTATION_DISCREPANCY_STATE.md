# Preparing tower labels from moments of all rotation tests

At a dyadic junction let \(a\) be the incoming prime residue, \(\xi\) the native root at this degree, and \(B\) the combined energy cap. A trial split \(e,B-e\) leaves one variable \(r\in\mathbb F_p\). The child residues are \(r\) and \((a-r)/\xi\). The construction below gives every ground label weight one before normalization. It computes the normalization and prepares the state without listing the labels that survive the rotations.

## Input windows and moments

For each tested split \(e\), supply an integer loss \(D_e(r)\ge0\) that vanishes whenever the two physical child words meet that split. Take, for example, the sum of the violated necessary interval tests at **every** signed rotation, exchanging child budgets at odd rotations. Equivalently, if \(d_c(x)\) counts violated tests on every conjugate \(hx\), \(h\in\langle\xi^2\rangle\), in both child menus at cap \(c\), use
\[
                 D_e(r)=d_e(r)+d_{B-e}((a-r)/\xi).
\]
The same two child functions work at every incoming \(a\). If their zero sets describe the projected windows exactly, the zeros of \(D_e\) give the full rotation intersection for that split. Necessary tests give a superset. The root mixed test uses \(a=0\), \(1\le e<B\), \(r\ne0\). Other junctions may include zero residues and endpoint splits. [Alternating budgets and arbitrary incoming targets](PAIRED_STRIDE_STATE.md)

Assume the input gives \(D_e\) as a signed integer sum of at most \(L\) modular interval indicators, including constants. A term tests \([\alpha r+\beta]_p\in[l,u]\), with least nonnegative reduction. A cyclic interval splits into at most two such terms. Include the cost of acquiring these data. An existential union of signed progression windows generally supplies an *occurrence count*. Its positivity indicator requires a separate construction before using it as an interval term.

For a label prefix \(I\), compute \(C_j(e,I)=\sum_{r\in I}D_e(r)^j\) for \(0\le j\le 2k\). Expand a power into at most \(L^j\) ordered products. In each product impose
\[
        r\in I,\qquad l_i\le \alpha_i r+\beta_i-pv_i\le u_i
        \quad(1\le i\le j).
\]
Every accepted \(r\) determines all its integer wraps \(v_i\) uniquely. Consequently the integer point count of this bounded polytope equals the desired intersection size, including for repeated tests or constant slopes. Sum the counts with their signed coefficients. Prefixes of a tag register simply select a sublist of splits. For fixed \(k\) this is polynomial in the written menus, the number of splits and all binary lengths, with no factor \(p\). At growing \(k\) charge both the expansion and the counting algorithm at dimension \(2k+1\). Fixed-dimensional polynomiality alone gives no quasipolynomial bound for an arbitrary growing order. [Barvinok's integer point counting theorem](https://doi.org/10.1287/moor.19.4.769)

### Recovering exact window misses from progression counts

A signed progression source gives an exact loss when its positive multiplicities take few distinct values. A progression has labels \(b+vi\bmod p\), \(0\le i<N\). For \(v\ne0\bmod p\) its contribution at \(r\) is the constant \(\lfloor N/p\rfloor\) plus the indicator \([(r-b)/v]_p<N\bmod p\). A constant label contributes \(N1[r=b]\). Signed summation therefore represents the full nonnegative integer occurrence count \(H(r)\) by modular intervals. Use the separate occurrence counts for the two child menus, so that a label passes when both are positive.

Try degrees \(s\le t\). For each, minimize \(\sum_r H(r)F(H(r))^2\) over monic rational \(F\) of degree \(s\). The required moments through order \(2s+1\) are obtained as above. A zero optimum proves that \(F\) vanishes at every positive multiplicity. At the first successful degree its roots are exactly the distinct positive multiplicities, since the monic product over all of them is feasible and each root is required. Thus \(F(0)\ne0\) and \(F(H(r))/F(0)\) is the exact miss indicator, including when all multiplicities are zero. The test uses no multiplicity values as advice. Affine relabelings reuse the same polynomial when it was certified on the full residue field.

Substituting these polynomials into the rotation loss prices the true intersection of the supplied projected supports. With degrees at most \(t\), an order-\(2k\) loss moment expands to modular products of degree at most \(2kt\), irrespective of the number of rotations. Both \(k\) and \(t\) enter the expansion and counting costs. An arbitrary signed progression menu can have many distinct positive multiplicities.

## Computing the normalization

Write \(m_j\) for the moments summed over the whole tagged domain and \(M\) for an integer upper bound on all losses, obtainable from the written coefficients. The square-polynomial bound is
\[
                    U_{\rm sq}=\min_{\deg P\le k,\,P(0)=1}
                           \sum_{e,r}P(D_e(r))^2 .
\]
Its Gram matrix is \(H_{ij}=m_{i+j}\). Fix the constant coefficient and solve the rational normal equations. They are consistent even when the Gram matrix is singular, by the least-squares interpretation. The size of the matrix and the bit lengths of its entries bound the bit lengths of one solution by determinant estimates. If the observed positive losses take at most \(k\) values, a polynomial vanishing at all of them attains the exact number \(N_0\) of zero tags. The minimization needs none of the values as advice.

The integer range allows a sharper bound at the **same moment order**. Put \(h=\min(2k,M)\) and write \(Q(x)=\sum_{j=0}^h q_jx^j\). Compute
\[
  U=\min\left\{\sum_{j=0}^{h}q_j m_j:
      Q(0)=1,\quad Q(s)\ge0\text{ for each integer }1\le s\le M\right\}.
\]
Then \(N_0\le U\le U_{\rm sq}\). When \(h=M<2k\), interpolation on \(0,\ldots,M\) represents the same weights with degree at most \(h\). For a lower bound \(V\), maximize the same objective with \(Q(0)\le1\), \(Q(s)\le0\) for \(1\le s\le M\). The interval \([V,U]\) is the tight range for zero mass among *nonnegative real histograms* on this grid with the given moments. This follows by finite linear-programming duality. The primal upper dual normally allows \(Q(0)\ge1\). Scaling such a majorant to equality preserves feasibility and can only reduce its objective.

Both rational programs have a polynomial-bit separation oracle even when \(M\) is large in binary. Over \(1,\ldots,M\) a polynomial attains its discrete extremum at an endpoint or at an integer adjacent to a real root of its derivative. Isolate those roots, check the surrounding integers exactly and return a violated constraint when one exists. A constant polynomial needs only an endpoint check. The normals \((1,s,\ldots,s^h)\) have \(O(h\log(M+1)+1)\)-bit entries. Since \(h\le M\), evaluations on the entire grid span coefficient space. A finite optimum admits a vertex with polynomial-bit coefficients by Cramer's rule. One may therefore impose a polynomial-bit bounding box for exact separation and optimization. [Grötschel, Lovász and Schrijver on rational separation and optimization](https://link.springer.com/book/10.1007/978-3-642-78240-4)

If all positive losses lie in the union of \(k\) pairs of adjacent positive integers, then \(U=N_0\) automatically. For a pair \(s,s+1\) use the factor \((x-s)(x-s-1)/(s(s+1))\), nonnegative at every integer and equal to one at zero. Multiply the factors and apply the bound. A singleton can use a square or a pair that covers it. For example, with counts \(1,50,300\) at losses \(0,1,2\), the first two moments are \(650,1250\) and \(m_0=351\). The square fit gives \(351-650^2/1250=13\). The integer majorant \((x-1)(x-2)/2\) gives \(U=1\).

## Preparing and verifying the state

Fix an optimal majorant \(Q\) at the root, or use \(Q=P^2\) from the square fit. If \(U=0\) there are no zero tags. Otherwise the weight of any tag-and-label prefix is a linear combination of its moments. These rational weights are nonnegative and exactly additive across children. At each nonzero prefix prepare the next bit with squared amplitudes equal to the two child weights divided by the parent weight. This gives the ideal pure state
\[
               \sum_{e,r}\sqrt{Q(D_e(r))/U}\,|e,r\rangle .
\]
Only one prefix computation per depth is needed coherently. Conditional rotations to precision \(O(\epsilon/b)\) at \(b\) binary levels give trace error \(O(\epsilon)\), with reversible arithmetic at the computed bit lengths. One may optimize a separate majorant for each split and sum their normalizations. To omit the split tag, sum these prefix weights over \(e\) before preparing the label bits. This gives the pure label state with the same marginal probabilities.

At the native root let a mixed minimum have energy \(\mu\le B\). Its label \(r\ne0\), since otherwise either nonzero child would be a shorter native word. Under \(X\)-rotation the label is multiplied by \(-\omega\), of order \(2n\). Each of these \(2n\) distinct labels has \(B-\mu+1\) possible starting splits at which every rotation test passes. Each such tag has weight one. Computing canonical cheapest physical lifts of the two children at the given label and cap \(B\) thus gives ideal ground probability at least
\[
                     \frac{2n(B-\mu+1)}{U}.
\]
This bound assumes the full positive split list. At one specified eligible split, even rotations alone guarantee \(n\) labels. With a reduced menu count the eligible tags actually guaranteed. Charge the physical completion calls separately and use the original pure-child check for pure minima. With a promised mixed minimum, \(2n/U\) already gives a computable lower bound before knowing \(\mu\).

There are two further input certificates.

* If \(\lceil V\rceil>0\), marking \(D=0\) in the prepared state has success at least \(\lceil V\rceil/U\). The accepted state is uniform on all zero tags because \(Q(0)=1\). Amplification costs \(O(\sqrt{U/\lceil V\rceil})\) preparations up to the desired error factor. An independently proved lower bound on \(N_0\) works as well. Alternatively one extra moment computes \(S=\sum DQ(D)\). Integer positivity gives \(U-S\le N_0\le U\), and \(S=0\) certifies exact concentration on zero tags.
* If \(\lfloor U\rfloor\) is small, list every zero tag by bisecting prefixes and discarding those of weight below one. At any one depth at most \(\lfloor U\rfloor\) prefixes can survive. The number of tested children is \(O(1+b\lfloor U\rfloor)\), and evaluating \(D\) at the leaves removes residual false positives. Refitting a majorant on each visited prefix preserves this bound since the sum of the child optima is at most the parent optimum.

## Certifying the whole recursion before visiting its targets

Suppose the complete tower down to scalar leaves has input-acquired interval tests at each degree, side and budget. At each junction their losses are nonnegative and every feasible split has loss zero. Each interval term must have coefficients known for its schedule and an argument *affine in both the incoming and outgoing target*. This includes the child functions \(d_c\) above. If a window changes its coefficients after inspecting the incoming target, charge a separate representation or acquisition for that dependence.

Fix a root-to-leaf schedule of \(h=\log_2 n\) child sides and budget splits. Use successive target residues \(a_1,\ldots,a_h\) as its free variables, with \(a_0\) the given root target. On edge \(i\), a left step makes the visible left residue \(a_{i+1}\) and the right residue \((a_i-a_{i+1})/\xi_i\). A right step makes them \(a_i-\xi_i a_{i+1}\) and \(a_{i+1}\). The edge loss \(D_i\) depends only on the two adjacent variables. Sum the edge losses to form a single integer path loss \(\Delta\). A path has \(\Delta=0\) exactly when all its edge tests pass. The scalar leaf cap can optionally be included as a modular interval test for centered reduction. It is also cheap to check after listing.

In a term of \(\Delta^j\) at most \(2j\) target variables occur, even when \(h\) is large. Every untouched target variable contributes its full range size, or its range size after a prescribed binary prefix. Count points using just the touched variables and the at most \(j\) wraps. The dimension is at most \(3j\). Explicitly, if every edge has at most \(L\) interval terms there are at most \((hL)^j\) products per schedule. A degree-\(t\) polynomial expansion of occurrence counts increases the number of interval factors per product to at most \(jt\). The analogous sparse-coordinate bound still applies. Independent interval bounds on the target coordinates, including a nonzero mixed root label, can be imposed directly whenever they describe the path domain. Unrestricted child targets suffice for an upper bound.

There is a sharper count that also works with dense affine arguments. On a \(d\)-dimensional affine space over \(\mathbb F_p\), suppose \(j\) tested affine functions have linear rank \(s\). Choose \(s\) independent outputs as coordinates. Each output tuple in their box has \(p^{d-s}\) preimages. Impose the remaining \(j-s\) intervals with one wrap each. The resulting polytope has at most \(j\) integer variables. For a lexicographic prefix substitute its completely fixed coordinates, solve the remaining affine equations, and append the one partial-coordinate interval as an extra test. The dimension is then at most \(j+1\). Empty affine systems contribute zero.

Enumerate the side and budget schedules, at most \((2(B+1))^h\), and sum their path moments. At a polynomial numerical \(B\) and fixed orders this preprocessing has quasipolynomial bit cost, provided the written menus do. Computing the integer-grid majorant gives a *single input number* \(U_{\mathrm{path}}\) bounding all zero paths at full depth, with schedule tags and duplicate calls counted. Its prefix weights are obtained by the same calculation, restricting the schedules and the coordinate bounds.

List its zero paths with \(O(1+h\log((B+2)p)\lfloor U_{\mathrm{path}}\rfloor)\) prefix queries. Each record supplies every split and both child targets on the path. Build a table of the internal split records. At scalar leaves price centered lifts, also honoring any requested nonzero flag. Work back up through this table, retaining a split only if both of its child states have a feasible entry. Combine the original child words and verify their physical energy. Every true root witness gives a zero path along each of its leaf branches, so all table entries needed to reconstruct that witness occur. Conversely each word retained by the bottom-up calculation meets the original target and budget. For an exact minimum, minimize the actual additive energy at each entry. At a root seeking a nonzero word, propagate a Boolean nonzero flag or handle pure cases separately. Child tables key on the original target, budget, and physical junction, so incompatible partial paths cannot introduce a spurious word.

Thus a quasipolynomial \(U_{\mathrm{path}}\) certifies a quasipolynomial exact whole-tower solve, including failed subproblems, before proposing any unknown intermediate residue. The same number may be large, and its computation alone gives no uniform upper bound for dense native primes.

## A pure initial state on complete native words

Suppose \(0<B<p^2/4\) and \(p\) is odd. Use \(n\) leaf residues \(x_i\) subject to the actual equation \(\sum_i\omega^i x_i=0\bmod p\), excluding \(x=0\). Introduce nonnegative integer budgets \(b_i\) summing to \(B\). All tower targets are known linear functions of \(x\), and every node budget is the sum of its leaf budgets. At leaf \(i\) count one miss unless
\[
                          \operatorname{center}_p(x_i)^2=b_i .
\]
At fixed \(b_i\) the passing residues consist of at most two singletons. Add any supplied nonnegative internal rotation losses that vanish at the physical split for its actual budgets. Let \(\Delta_b(x)\) be the total on the complete tree. Its zero tags are in bijection with the genuine native words of energy exactly \(B\). The cap makes all their digits centered and each word determines its unique correct budget assignment. This includes pure minima.

To compute moment \(j\), expand by choosing the \(j\) local terms. Each term from the rotation menus above reads at most two child budgets and an affine residue function whose coefficients are determined by those budgets. Enumerate just these at most \(2j\) budget values. Count all consistent assignments of the remaining budgets by tree dynamic programming. Each leaf has one assignment at each permitted cost \(0,\ldots,B\). At a junction convolve the two cost arrays, truncate above \(B\), and impose the pinned subtree sums. Read the root coefficient at \(B\), at \(O(n(B+1)^2)\) arithmetic cost. Independently count the residue assignments by the affine-rank calculation including the native prime equation. When a prefix admits \(x=0\), subtract this one residue point if its interval tests pass. Multiply the residue and budget counts. The same calculation with \(j=0\) gives the size of the base domain.

With at most \(L\) term slots at a junction for any pair of budgets, pad shorter menus by zero. At most \((O(nL))^j(B+1)^{2j}\) choices precede the budget and residue counts. The latter have dimension at most \(j+1\) with a residue prefix. A term that is itself a product is charged at its actual number of interval factors. Intermediate counts have polynomial bit length at fixed order. Menus must be computable at the named node and budgets at charged cost.

Compute the integer-grid majorant from the full joint moments. For each **physical residue prefix** sum over all budget assignments by the same dynamic program. Conditional rotations using these weights prepare the pure state
\[
  \sum_{\substack{x\ne0\\ \sum\omega^ix_i=0}}
      \sqrt{\frac{\sum_b Q(\Delta_b(x))}{U_{\rm tree}}}\,
             |\operatorname{center}_p(x)\rangle,\qquad
    U_{\rm tree}=\sum_{x,b}Q(\Delta_b(x))>0 .
\]
Centering is a reversible change of encoding. The state has no split registers and every basis word already satisfies the native prime. With \(B=\mu\), its physical ground probability is **at least \(m_B/U_{\rm tree}\)**, where \(m_B\ge2n\) counts all minimum words. Each has one zero-loss assignment with weight one. Other budget assignments on that same word can increase its probability. The equality \(m_B/U_{\rm tree}\) is the success probability if one instead prepares the tagged state and marks exact zero loss. On this marked branch computing the squared digits clears the budgets and gives a uniform physical shell state. Prefix preparation for the tagged variant adds the budget registers at the end and pins their visited coordinates in the same dynamic program.

This gives a state directly on complete words with no final fiber search. At any specified \(B\), \(\lfloor U_{\rm tree}\rfloor=0\) certifies an empty shell, and a small upper bound lets tagged prefix listing decide it exactly. The construction pays for numerical \(B\), the chosen moment order and the supplied tests. A uniform overlap guarantee for the dense family still requires a bound on an input-derived normalization or a different preparation with a proved ground probability.

The initial preparation need not receive the minimum energy. Let \(B_0\) be a positive integer input upper bound with \(B_0<p^2/4\). Select \(B\) uniformly from \(1,\ldots,B_0\), with a fixed native fallback when a chosen normalization is zero. This can be a tagged circuit, or the two stages can be sampled classically. The probability of measuring an actual minimum is at least \(m_\mu/(B_0 U_{\rm tree}(\mu))\) before synthesis error. Thus a polynomial numerical \(B_0\) costs only a polynomial factor. For a fixed input menu of loss functions with the same zero-tag guarantee and \(Q(0)=1\), one may compute all their normalizations at each budget and use the smallest positive value. Every trial menu and prefix operation must fit the claimed cost. Only the unknown winning budget needs a favorable normalization for this overlap guarantee.

### Why the physical pivot changes this bound

For the whole-tree proposal above, suppose each internal test reads only the two child targets of its own node. Fix all budgets. Choose a sibling pair outside which variations will take place and fix it at a nonzero value. In each of \(m\le n/2-1\) other disjoint sibling pairs, vary the digits while holding the pair's parent target fixed. This gives a complete affine copy of \(\mathbb F_p^m\) in the original prime hyperplane. All higher-node tests stay fixed, so the restriction of the loss is a constant plus a sum of \(m\) functions of one variable. For a degree-\(k\) nonnegative majorant its restriction \(F\) is a sum of functions each depending on at most \(k\) variables.

On this fiber, projection onto the space of interactions through order \(k\) has reproducing kernel
\[
 K_z(y)=\sum_{|S|\le k}\prod_{i\in S}(p\mathbf1_{z_i=y_i}-1)
\]
for the uniform measure. This follows by expanding the identity as the product of the constant projections and their orthogonal complements, retaining supports of size at most \(k\). Hence \(F(z)=\mathbb E_y K_z(y)F(y)\). Nonnegativity bounds the fraction of fiber mass at any single point by \(p^{-m}\sum_{j\le\min(m,k)}\binom mj(p-1)^j\). At energy through \(B\) there are at most \((2\lfloor\sqrt B\rfloor+1)^m\) allowed points on a fiber, since specifying the first digit of each varied pair fixes its second digit. Partition by the fixed data, sum over budgets, and allow all \(n/2\) choices of a nonzero anchor pair to cover every nonzero affordable word. The probability of any affordable physical output is bounded above by
\[
 \frac n2 (2\lfloor\sqrt B\rfloor+1)^m p^{-m}
 \sum_{j=0}^{\min(m,k)}\binom mj(p-1)^j .
\]
Taking \(m=n/2-1\) gives exponentially small probability in \(n^2\) at \(\log p=\Theta(n)\), \(B=O(n)\), and \(k=\operatorname{polylog}n\). This bounds the actual physical marginal including all budgets. Tests involving changing coordinates of several sibling pairs need a separate interaction bound. Starting on an exact physical shell in all coordinates except a dependent pivot eliminates these unrestricted sibling fibers. [Physical-pivot construction](PIVOT_LEVERAGE_STATE.md)
