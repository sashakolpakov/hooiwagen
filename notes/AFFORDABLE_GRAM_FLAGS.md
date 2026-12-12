# Selecting the coordinate order before preparing the tower state

An ordered sequence of integral linear readings defines nested affine lattice fibers, called a flag here. The algorithm finds a favorable flag in a written catalogue, including flags whose readings are rational mixtures in small spans. It pays for failed choices. The energy is \(q(z)=z^\top Gz\) with \(G\) positive definite and rational. The cap \(B>0\) can be the energy of an input incumbent. [Physical state on a flag](CONDITIONAL_FOURIER_PILOT.md#clipping-the-next-coordinate-to-its-exact-energy-window)

## The conditional stride

Work in an \(m\)-dimensional full-rank lattice \(L\) and its translate. Let \(S\) be the rational span of the covectors already read and let \(K_S=L\cap\ker S\). For an integral covector \(u\in L^*\) outside \(S\), put
\[
 d_S(u)=\gcd\{u(w):w\in K_S\},\qquad
 \lambda_S(u)=\operatorname{dist}_{G^{-1}}(u,S)/d_S(u).
\]
Here \(d_S(u)>0\). A basis of \(K_S\) gives the gcd, projection is a rational Gram computation, and an integer-coordinate affine lift supplies the residue modulo \(d_S(u)\). Subtract the reading at the real minimum of the preceding fiber and divide by \(d_S(u)\). The next reading \(\beta\) lies on a translate of \(\mathbb Z\) and contributes \(\beta^2/\lambda_S(u)^2\) to the exact minimum real energy of the new fiber. This follows by orthogonal projection onto the residual direction of the new row. Include any initial affine energy once. Restrict the shifted integer grid to the remaining budget.

For \(S\subseteq S'\), \(u\notin S'\), the gcd can only increase by divisibility, and the projection distance can only decrease. Thus \(\lambda_{S'}(u)\le\lambda_S(u)\). These widths are independent of the measured values. Recomputing the primitive step on the actual lattice is necessary for a redundant catalogue.

## Finding a flag competitive with the best ordering

Let \(N\) be the number of written integral covectors, and prescribe a maximum exact leaf dimension \(h\). For a flag put \(w_i=B\lambda_i^2\), \(v_0=\lceil\log_2(2m)\rceil+2\), and \(v_k=v_0+2k\). Use the fractional optimization
\[
 V_{\rm flag}=\max\sum_{ik}v_k x_{ik},\qquad
 x_{ik}\ge0,\quad \sum_kx_{ik}\le1,\quad
 \sum_{ik}(2^k-\tfrac12)^2 x_{ik}/w_i\le1 .
\]
Include bins \(k\ge0\) whose individual energy cost is at most one. For \(m\ge2\), the clipped preparation puts probability at least \(2^{-V_{\rm flag}}/4\) on every affordable prefix of the flag. The program has polynomial bit size.

Suppose some order ends with at most \(h\) unmeasured dimensions and has \(V_{\rm flag}\le V\), where \(V\ge v_0\). Set \(T=V/v_0\). Repeatedly add any independent row with \(w\le T\). At a stall branch on the next row and resume this closure. Stop successful branches at residual dimension \(h\). Stop other branches after \(\lfloor T\rfloor\) paid choices. No tuple of measured values is used in this search.

* Closure contains the entire span reachable by free steps from the current state. Each step of a proposed free sequence is already in the span or remains eligible by width monotonicity.
* The hidden flag has at most \(\lfloor T\rfloor\) rows of width \(w>T\). Each such row admits its first bin at cost below \(1/(4T)\). If there were more than \(T\), a fractional assignment of mass just above \(T\) on these bins would have cost at most one and objective larger than \(V\).
* Follow the hidden ordering, skipping rows already acquired. At a stall, try the first missing hidden row. Its width is at most its original width. Each paid choice is charged to a distinct expensive hidden row. On this path the LP contribution of all paid rows together is at most \(V\), by mapping their bins into their original rows with weakly smaller energy costs.
* The free rows together contribute at most \(4V\). For every \(k\ge0\), \(v_k/(2^k-1/2)^2\le4v_0\), and all rows share one energy budget.

The search therefore finds a flag with \(V_{\rm flag}\le5V\), verified by solving its own LP. The number of geometry states is \(N^{O(1+V/v_0)}\) for \(N\ge2\), with polynomial work per state. One can try \(V\) by doubling. Dimension one has a direct affine solve.

## Rational mixtures and physical readout

Allow a hidden next covector to belong to \(S+\operatorname{span}_{\mathbb Q}I\) for an unknown subset \(I\) of at most \(d\) catalogue rows. Neither its coefficients nor the index of the written rows in that span need be bounded. In the dual of \(K_S\), intersect the restricted rational span of \(I\) with \(K_S^*\) by integer normal form. Solve exact SVP there in rank at most \(d\), with its induced dual metric. A shortest vector in this intersection is primitive in \(K_S^*\). It lifts to \(L^*\) because \(K_S\) is primitive in \(L\). Its norm is at most the primitive restricted length of any hidden nonzero row from this span. Thus one local solve detects the existence of a free row.

Close under free rows from all such subsets. At a paid step try a subset \(I\), repeatedly taking its shortest remaining primitive direction with intervening global free closures. Try stopping after each of the first \(d\) steps. As long as the hidden row has not been absorbed, the next width is at most the hidden width. Each step lowers the dimension of the image of \(\operatorname{span}I\) modulo the accumulated span. One stopping choice therefore absorbs the hidden row in at most \(d\) additional directions. On the winning schedule each paid hidden row incurs at most \(d\) copies of its width. Mapping a feasible paid-bin assignment into the hidden rows and dividing its masses by \(d\) shows that the paid contribution is at most \(dV\). Free rows retain their joint \(4V\) bound.

**Bit cost.** In the dual lattice \(L^*\) let \(P_S=S\cap L^*\). The primitive one-row extension has dual-metric covolume ratio \(\det(P_{S+\mathbb Q u})/\det(P_S)=\lambda_S(u)\). Indeed restriction \(L^*\to K_S^*\) is onto, its kernel is \(P_S\), and the quotient row is primitive. Every hidden width with an admitted bin satisfies \(\sqrt{w_i}\le 2^{V+2}\), by putting unit mass in its largest bin. The inequality also holds for a row without bins. On all branches truncate widths above \(2^{V+2}/\sqrt B\) before accepting a direction. This retains the guaranteed path. Starting at covolume one, the product of the accepted primitive lengths bounds the covolume of every prefix span by a number of polynomial bit length in \(m,V\) and input size. In original dual-lattice coordinates Cauchy–Binet and the least eigenvalue of the known dual Gram matrix then bound its primitive integer minors. Use normal-form bases of these spans to avoid height growth from repeated lifting. A proposed direction from a bounded parent uses polynomial-bit local normal forms, with a polynomial-bit shortest representative in its supplied metric. On an affine path a single normal-form solve from the original rows gives a bounded-bit lift for its specified values. Equivalently keep the actual real minimum point of a surviving affine fiber, which has original energy at most \(B\), and reduce its difference to an integer lift modulo a reduced kernel basis.

The total geometry and endpoint cost is bounded by
\[
 (2+N)^{O(d(1+V/v_0))}(2+d)^{O(1+V/v_0)}
 \;2^{O(d^2+h^2+(d+1)V)}\,\operatorname{poly}(S_{\rm in},m,V).
\]
Here \(S_{\rm in}\) includes the cost of writing the catalogue. For a single written row per choice the earlier bounds apply directly.

The clipping probabilities are rational and decrease by integer distance from the preferred reading. One can prepare the state, or deterministically enumerate all prefixes of probability at least \(2^{-\lceil(d+4)V\rceil}/4\) on the selected flag. Every ancestor of a retained path also exceeds the floor. At each depth the number of such prefixes is at most the reciprocal floor because their total probability is at most one. Only the nearest readings with sufficient conditional mass need be visited. Exact comparisons use the telescoping tail sum. Solve the remaining affine fibers in their true metric, excluding zero. A verified all-word bound gives a minimum under the cap or an empty-ball certificate. A verified orbit-average bound suffices if it ensures that one rotation of every affordable word is retained. A promise about a single unknown optimum suffices to recover it but does not by itself certify other empty queries.

**The flag need only exist at the unknown minimum.** Scale the input energy to integers and obtain an upper bound \(U\) from a nonzero input word. On trial cap \(B\), run the bounded flag search and the exact readout when its LP verifies. Its three possible results are an exact minimum, an empty ball, or an unresolved cap. The cost certificate of any fixed flag is nondecreasing in \(B\), because increasing the cap only admits more bins and weakens their energy constraints. Hence if the hypothesized flag exists at \(\mu\), every cap at or below \(\mu\) is resolved at the same resource budget. Bisect the integer interval \([1,U]\). On a certified empty ball discard the lower portion through \(B\). On an unresolved cap try the lower portion strictly below \(B\). A returned minimum is already verified against every word through the cap. Under the promise the search reaches a resolved occupied cap in \(O(\log(2U))\) calls. When a run exhausts its interval without a witness it reports unresolved and may increase its resource budget. Discarding an unresolved upper portion for this run is never used as evidence of emptiness. This removes any assumption that the input incumbent is close to the minimum.

## Orders that work on just the winning path

There is a second way to select an order when whole-ball estimates are too expensive. Given the actual affine fiber and a row, its raw integral candidate values are the arithmetic progression furnished by the gcd intersected with the projection of the real energy ball onto that row. Pinning a further reading shrinks this set by inclusion. Empty candidate sets certify an empty branch. Greedily pin singleton readings, skipping rows already in the rational span. Each pin drops the dimension. For a fixed raw priority on each row, such as increasing absolute value with signed ties, a surviving value's rank can only improve after any extra pins. Ranks and their inverses on these progressions and intervals require polynomial bit cost.

Suppose some unknown adaptive order on the path of a particular minimum reaches a priced leaf of dimension at most \(h\) after \(k\) choices that were not forced. Write \(j_i\ge1\) for the ranks of its values in their raw priority at those choices. Select a row uniformly from the remaining independent catalogue rows at each stall. Sample its allowed rank with probabilities proportional to \(1/(j(j+1))\). Free closures then resume. Emulate the hidden path, taking its first missing row. All earlier hidden singleton pins have already become forced, redundant or acquired on this path. Each surviving hidden choice has probability at least \(1/(N j_i(j_i+1))\). No charge is incurred when an extra free reading has already fixed its value. Exact completion or a cap of \(k\) paid steps now gives success probability at least
\[
 N^{-k}\prod_{i=1}^k [j_i(j_i+1)]^{-1}.
\]
No promise is required on other paths. A preset lower probability cutoff also permits deterministic traversal with reciprocal-cutoff cost. This result allows large unconditioned loss and requires the small ranks and the small leaf to occur on the same minimum. Fixed raw priorities ensure monotonicity when the simulated history differs from the hidden one.

On \(n=4,p=17,\omega=2\), the native incumbent gives cap five. With a six-row catalogue, including nonbasis and multiple rows, one paid choice and two free choices yield primitive squared lengths \(5,1/5,5/289\) and conditional integer strides \(1,3,17\). Twelve catalogue checks and one LP attested loss 14. Independently checking all 108 independent three-row orderings gives the same least LP value. In a separate two-row span the individual scaled widths are both 25 and the primitive mixed width is \(25/17\), within the free threshold of two. The state followed by the exact one-dimensional leaf gives a minimum with probability \(99/160\). LLL already gives the minimum on this input. [Exact flag replay](../code/experiments/affordable_gram_flags.py)

Uniform coverage remains open. The selection theorem supplies an order from the input under a quantitative existence condition. It does not yet force the stated loss or the target-sensitive path bound for every original metric and prime.
