# Preparing a minimum from child priority orders

At an even/odd tower junction, both children must agree on one prime residue. A shared random bucket can make a minimum the first eligible label on both sides. The resulting overlap is controlled by the number of labels ahead of that particular minimum in the child orders. When an unknown complementary price induces favorable orders, a rational linear program discovers a short list of labels to complete. Both procedures specify the initial state before learning which label wins.

## Physical labels, costs and priorities

For the native split \(f=u(X^2)+Xv(X^2)\), take the common key
\[
r=u(\omega^2)=-\omega v(\omega^2)\pmod p.
\]
In the coefficient metric \(q(f)=q(u)+q(v)\). In each child retain its attained label set \(A_i\) and its exact minimum completion cost \(E_i(r)\) at each attained key. A common key gives an original feasible pair by joining two minimizing completions. Fix deterministic representatives when a fiber has ties. A finite cap can be obtained from any verified incumbent, provided each child domain retains all components of a parent optimum. At key zero, price the nonzero pure lanes separately, or use explicit zero/nonzero flags in the child domains. These flags also handle positive-word requirements at a general node. In what follows every diagonal in the chart is an eligible parent completion. The same argument applies to other additive junctions with this property.

Write \(z(r)\in\mathbb Q^d\) for known input features and \(t_i(r)\) for an injective, rational, input-defined tie order on each side. For a real price \(\lambda\), order the left and right labels by the respective pairs
\[
(E_L(r)+\lambda\cdot z(r),t_L(r)),\qquad
(E_R(r)-\lambda\cdot z(r),t_R(r)).
\]
Fix any winning shared label \(r_*\) of total physical energy \(\mu\). Write \(P_L,P_R\) for its strict predecessor sets in these orders and \(h=|P_L\cup P_R|\). Thus \(h\le\operatorname{rank}_L(r_*)+\operatorname{rank}_R(r_*)-2\), counting each distinct native residue once. The preparation bounds below apply to any such \(\lambda,r_*\). The algorithms using the linear program receive neither one.

## A shared bucket chosen before completion

First suppose that the two priority orders can be queried. The bucket result applies to any fixed strict orders. Choose \(\alpha\ne0,\beta\) uniformly in \(\mathbb F_p\), partition the canonical representatives of \(\alpha r+\beta\) into \(q\le p\) consecutive bins whose sizes differ by at most one, and choose one bin uniformly. Each child returns its first label in that same bin. If the labels agree, join their physical completions. Use a flag and a fixed fallback on the other branches. Keep the seed and flag registers.

Conditional on the transformed position of \(r_*\), each different label is uniform on the other \(p-1\) sites. Its probability of sharing the target bin is at most \(\lfloor(p-1)/q\rfloor/(p-1)\le1/q\). By a union bound, the preparation returns \(r_*\) with probability at least
\[
\frac{1-h/q}{q}.
\]
At \(q=p\) the exact probability is \(1/p\). Choose \(q=\min(p,2(h+1))\) when a rank bound is available. Without a supplied rank, use bin counts \(1,2,4,\ldots\), ending at \(p\). A uniform level loses a factor \(O(1+\log p)\). A level law proportional to \(1/(j+1)^2\), starting at \(j=0\), gives mass \(\Omega(1/((h+1)(1+\log(h+2))^2))\) to the target. Indeed the first level of size at least \(2(h+1)\), or the final singleton level if it comes first, gives the asserted bound. Distinct successful output labels define disjoint events, so their probabilities add. Preparing a uniform seed to prescribed trace-distance error uses the usual finite-register approximation and changes a measured event probability by at most that error.

The degree-eight replay uses a dyadic hash. Embed the labels injectively in \(\mathbb Z/Q\), \(Q\) a power of two, take a uniform odd multiplier and a uniform shift, and partition into \(q\) dyadic bins of width \(w=Q/q\). For distinct labels set \(s=2^{v_2(r-r')}\). If \(s\ge w\) the pair never collides. Otherwise \(k=w/s\) is even. For \(q\ge2\) the signed differences \(js\) with odd \(0<j<k\) have collision weight \(1-j/k\) under the shift. Their weights sum to \(k/4\) on each side. There are \(Q/(2s)\) equally likely odd-multiplier differences, giving collision probability \(1/q\). The one-bin case has probability one. Thus the same union bound holds. Here the final singleton level is \(Q\), and one may take \(Q=O(p)\).

Each trial uses two bucket-restricted child minimizations. Generating a modular permutation has polynomial bit cost. Its restriction on child optimization has to be priced over the whole seed family. A uniform circuit also pays the padded worst-case running time of the allowed branches.

## Finding a useful support with no supplied price

On the surviving left and right labels, use probability vectors \(a,b\) satisfying
\[
\sum_r a_r=\sum_s b_s=1,\qquad
\sum_r a_r z(r)=\sum_s b_s z(s),\qquad a_r,b_s\ge0.
\]
Minimize \((Q,T)\) lexicographically, where
\[
Q=\sum_r a_r E_L(r)+\sum_s b_s E_R(s),\qquad
T=\sum_r a_r t_L(r)+\sum_s b_s t_R(s).
\]
Use a deterministic optimal basic solution. Its support has at most \(d+2\) positive columns on the two sides together, since there are at most \(d+2\) independent equality rows. Minimizing the second objective on the first optimal face still permits an original basic solution. If the program is infeasible, the two feature convex hulls are disjoint (or one side is empty), so there are no surviving diagonals.

**Support lemma.** While \(r_*\) survives, the support contains \(r_*\) or a member of \(P_L\) on the left or \(P_R\) on the right. The diagonal at \(r_*\) is feasible. Adding \(+\lambda\cdot z\) to the left primary costs and \(-\lambda\cdot z\) to the right changes \(Q\) by zero on every feasible solution. If every supported priority is at least its side's target priority, then \(Q\ge\mu\). At equality each supported primary score must equal its side's target score. Each tie key is then at least its corresponding target tie key. If any supported label differs from \(r_*\), its strictly larger tie key has positive weight, so \(T>t_L(r_*)+t_R(r_*)\). That contradicts lexicographic optimality. The argument allows arbitrary real \(\lambda\) and distinct labels with the same feature vector.

**A blind support state.** Repeatedly take this basic support and delete every distinct label in it globally from both sides. Form up to \(J\) batches with a fixed empty convention and pad each to \(d+2\) slots. This preparation can build the batches entirely from tilted child pricing, before making any exact opposite-fiber queries. As long as \(r_*\) has yet to appear, each batch deletes a distinct predecessor. Hence \(r_*\) appears by batch \(h+1\). Draw a uniform batch and slot, complete its label on both sides, interleave the witnesses, and flag empty or incompatible slots. This gives probability at least \(1/(J(d+2))\) on the winning energy whenever \(J\ge h+1\), with the entire table or its bounded recomputation charged. Distinct winning labels covered by the schedule add separate slots. The budget can be fixed from the input. Bounds involving a hidden rank are guarantees on that input-specified state.

**Exact selection and certification.** For deterministic search, maintain the best verified energy \(U\), initially \(+\infty\) if necessary. In each round perform the following operations.

1. Obtain the basic solution and its primary lower bound \(Q\). On infeasibility all remaining diagonals are absent. Otherwise stop if \(Q\ge U\) and \(U\) is finite.
2. For each distinct support key, compute its exact diagonal cost and witness, or verify that its opposite fiber is empty. Update \(U\). If \(Q\ge U\), return the incumbent.
3. Delete all the tested labels on both sides and repeat.

Every removed diagonal has been priced, and every surviving diagonal dominates the current primary lower bound. This proves the certificate. For the round bound, if \(Q<\mu\), cancellation at \(\lambda\) forces a supported label with a strictly cheaper adjusted primary score than the winner on its side. This argument also applies after the winner has been tested and deleted. If \(Q=\mu\) and the round continues after the checks, \(U>\mu\). Consequently \(r_*\) survives and its absence from the support forces a predecessor by the lemma. Finally \(Q>\mu\) is possible only after an optimum has been priced, so that round stops. Every continuing round consumes a fresh predecessor. **At most \(h+1\) LPs suffice, including the last certificate.** Neither a trial minimum energy nor a preliminary search over smaller shells is required. Finite empty charts can be certified by exhaustion or disjoint hulls, with the work on them charged separately. An over-budget run can return its incumbent and lower bound.

There is also an explicit packing certificate. At any threshold \(B>Q\) the basic weights disprove feasibility of the price inequalities
\[
E_L(r)+\lambda\cdot z(r)\ge s,\qquad
E_R(r)-\lambda\cdot z(r)\ge B-s
\]
on the listed columns. Multiplying them by \(a_r,b_s\) and adding would yield \(Q\ge B\). Subsequent supports have disjoint keys. Thus \(k\) such batches certify that every proposed price and split at \(B\) requires at least \(k\) exceptional keys on the original domains. At \(B=Q\) the tie-order argument gives a target-specific predecessor charge. A strict infeasibility certificate requires \(Q<B\).

**A random bucket with an unknown price.** Run the matched LP inside the selected common bucket. On the event that it contains \(r_*\) and excludes its predecessors, the support lemma forces the unique lex-optimal marginals to be the two point masses at \(r_*\). Return that common label if the support is a shared singleton, else use a flagged fallback. The same clean-bin mass bound applies without learning \(\lambda\). There is an implementation using only primary prices if the left tie order admits prefix restrictions. In a clean bin every primary-optimal marginal is supported on hidden primary ties. All such left tie keys are at least \(t_L(r_*)\), and the target diagonal attains equality. Binary search for the smallest \(u\) leaving the primary optimum unchanged after imposing \(t_L(r)\le u\) on the left. For an integer tie key the number of solves is logarithmic in its range. This variant requires pricing the intersection of the chosen bucket and the tie prefix.

## The small dual and the cost of a tower

Suppose each rational feature, energy and tie key has bit length at most \(L\). At every basic solution, Cramer's rule on at most \(d+2\) columns bounds each weight and each objective value by \(\operatorname{poly}(d+1,L)\) bits. The same bound applies to every restricted domain. Choose a positive rational \(\epsilon\) smaller than the minimum possible gap of two distinct primary vertex values divided by \(1+2\max|T|\), using these determinant bounds. Minimizing \(Q+\epsilon T\) implements the stated lexicographic rule independently of the hidden price. Put \(c_i=E_i+\epsilon t_i\). The dual maximizes \(s_L+s_R\) in \(d+2\) variables subject to
\[
 s_L\le c_L(r)+w\cdot z(r),\qquad
 s_R\le c_R(r)-w\cdot z(r)
\]
over the two surviving domains. Exact minimization of each right side gives a separation oracle and a violated physical label when present. An exact label query must return a valid child word or certify emptiness. The bulk-deletion schedule has at most \(j(d+2)\) excluded labels after \(j\) rounds. If the label key is ordered, the remaining set is a union of at most \(1+j(d+2)\) intervals, allowing separation by that many restricted optimizations. Coherent use requires fixed tie-breaking and a reversible bounded-time implementation of the priced operations.

Strong rational LP optimization from this separation oracle needs polynomially many oracle calls in \(d,L\) and the explicit label input length. One can recover a finite optimal primal basis as follows. Given the scalar dual optimum \(v\), run the strong rational feasibility test with objective constraint \(s_L+s_R\ge v+\delta\), with \(\delta\) below the determinant gap for scalarized vertex values. Keep every original label inequality returned. A universal rational-solution bit bound for these dimensions and coefficient heights permits a box large enough for a feasible point of *any* subsystem at that threshold. Replaying the infeasibility trace on the recorded inequalities proves the restricted dual cannot reach \(v+\delta\). Its supremum is at least \(v\), so the gap bound forces its optimum to be \(v\). Solve the finite primal and take a basic optimum. The primary component can be read off this solution. An empty side or an unbounded small dual means primal infeasibility. This uses strong rational feasibility, including lower-dimensional feasible regions. [Grötschel, Lovász and Schrijver, *Geometric Algorithms and Combinatorial Optimization*, chapter 6](https://doi.org/10.1007/978-3-642-78240-4)

For input length \(S\), a logarithmic-depth tower stays quasipolynomial if at each reached level the charged number of calls and their nonrecursive overhead have logarithms bounded by \(\operatorname{polylog}S\), and the descriptions passed to child calls stay within the claimed bit and parameter bounds. Costs multiply along a path and add across the actual calls, including empty and tilted queries, exact opposite-label completions and all chart choices. A rank bound at the winning junction alone controls that junction's number of rounds. To certify a global minimum across a menu, the lower bounds or exact pruning on the other charts also enter. A randomness-based source only needs the input-weighted probability of producing some minimum and a bound on the cost of implementing the whole distribution.

## Repeating a split preparation locally in the full tower

At a depth-\(j\) node, let an input circuit propose a residue and child budgets, with a failure flag allowed. Given a proposed split, run the two child searches through the indicated budgets and verify the combined physical word at the parent. Use exact scalar leaves. Choose in advance \(t_j\) independent proposals per visited node and return the cheapest verified outcome among them. A node with no verified outcome returns a miss. Charge all proposals and both child searches, including branches whose true minimum exceeds a proposed budget.

Call a split successful for the following analysis if its two optimal physical completions give a parent optimum and each child has the same recursive guarantee. The scalar base case is exact. Suppose at the root and at every node on this recursively covered family the input proposal puts total probability at least \(\rho_j\) on successful splits. All remaining nodes need only respect their time limits and physical verification. Neither the algorithm nor the circuit receives the successful residues, budgets or energy. For depth \(d\) the probability that the returned word is a true minimum is at least

\[
 1-\sum_{j=0}^{d-1}2^j(1-\rho_j)^{t_j}.
\]

To prove this, condition on the first successful proposal at the node, whenever there is one. Choose it for the analysis using the proposal list alone. With fresh randomness in its two child searches, their failure probabilities sum to at most twice the next-level error bound. Success in both children gives a verified optimum among the outputs that the parent compares. Thus the error satisfies \(e_j\le(1-\rho_j)^{t_j}+2e_{j+1}\), with \(e_d=0\). This proof permits several distinct optima and different successful budgets. A fixed cap can force every off-path call to terminate at the same worst-case price.

In particular \(t_j=\lceil\rho_j^{-1}\log(2^j d/\delta)\rceil\) suffices for failure probability at most \(\delta\). The number of nodes paid at depth \(j\) is bounded by \(\prod_{i<j}2t_i\). For \(d=O(\log S)\), inverse-quasipolynomial local mass and quasipolynomial per-node proposal and verification cost give quasipolynomial total cost, including empty children, when query descriptions have bounded bit complexity throughout. One can use this bound with fixed trial budgets to obtain an instance guarantee even if the actual masses are unknown. This separates the required probability bound for a prepared split from the probability of guessing every split correctly on an unamplified run.

A reversible implementation can retain the trial seeds and proposal workspaces and has the same measured ground probability on the output word. If all minima form one known symmetry orbit, canonicalize the output under that group. On success the canonical register then has one fixed value. Copying it and reversing the computation gives the canonical word with workspace reset up to trace error \(O(\sqrt\delta)\), followed if desired by a coherent signed rotation. The mixed-node orbit window and its finite physical preparations are given in [Paired stride preparation](PAIRED_STRIDE_STATE.md).

## Finite mixed examples

The repetition bound also applies to a finite menu of preparations. A uniform choice among \(K_j\) input preparations loses at most a factor \(K_j\) in the largest probability of a recursively successful split. If each menu member supplies a computed lower bound \(1/U_i\) on such a split, one can choose the smallest finite \(U_i\) before invoking the children. The computational cost includes acquiring the menu and evaluating any bounds used in this choice. [Input-computed moment bounds](ROTATION_DISCREPANCY_STATE.md)

For \((n,p,\omega)=(8,337,191)\) the plain child orders use their own energy and break ties by residue. Each side contains 296 nonzero labels through child cap eight, with 256 shared. A uniform choice among twelve dyadic scales and their random multipliers, shifts and bins has exact unconditional mass \(18183/1048576\) on the 16 minimum labels of energy six. The finite replay enumerates 320 child words per side for these orders and checks its probability formula against a direct tiny hash enumeration. [Priority-bucket replay](../code/experiments/priority_tower_seed.py)

On the same input, the complementary orders from two projected carrier rows give \(287563/12582912\) mass and best maximum child rank 35, compared with 89 in the plain orders. The full four-row projection prices both child costs exactly here, giving \(2812517/6291456\) mass and best maximum rank one. That finite replay explicitly tabulates the prime residues and tests 1,920 wrap tuples at full rank. [Projected-priority replay](../code/experiments/projected_priority_tower_seed.py)

On \((8,3217,279)\) the full-projection threshold replay scans thresholds starting from energy one. The first ten caps give infeasibility of physical success through the cap by a price certificate. The first obstruction at cap 11 selects the three residue-orbit representatives \(1,68,155\) before querying their opposite fibers. Their prepared energies, including the fallback \(3217^2\), are \(3217^2,29,11\). This gives mass \(1/3\) on the mixed minimum in that first support. The search made 11 price requests, 21 separator LP calls, 6,400 child-row tests and three opposite-fiber lookups, after enumerating 1,281 child-ball words for the two orbit tables. A separate construction chooses one of the four projection ranks uniformly, takes the first right-child score including the left projection bound, and completes its tied fibers. Its four exact minimum probabilities are \(1/2,0,1/3,1\), giving \(11/24\) before choosing a successful rank. An independent physical audit through the resulting bound checks 69,233 words and finds 16 minima. The threshold replay implements the strict Helly obstruction, and the direct rank mixture implements its own stated source. [Exact child-pricing replays](../code/experiments/learned_tower_prices.py)

On \((16,1153,194)\), use the native Gram-LLL incumbent four as the child cap. The eight-rank source has exact mass \(41/120\) on mixed minima. The finite table version uses 1,713 enumerated child-ball words, 61 right label orbits, 488 right-label scores, five exact left-fiber queries and 4,765 left tails. The independent audit checks 34,145 physical words and finds 32 minima. The specific pricing and call counts matter because exact child-table construction can itself dominate the cost. Full-lane and scalar progressions give further finite preparations. [Projected-direction replays](NATIVE_PROJECTED_DIRECTIONS.md) · [Joint interval preparation](NATIVE_JOINT_INTERVAL_PRICE.md)

The remaining uniform question is whether the native input always supplies inexpensive child optimizations and a covering priority order, disjoint-support schedule, or other preparation of quasipolynomial cost with sufficient minimum probability. The overlap statements measure the prepared physical distribution directly.
