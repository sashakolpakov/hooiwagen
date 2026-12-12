# Exact score certificates on a native shell

Fix an integer energy \(B\), a physical coefficient order, and a row \(c\) representing native evaluation modulo \(p\).
A word has \(\sum_i x_i^2=B\) and must satisfy \(W(x)=\sum_i c_i x_i\equiv r\pmod p\).
The methods below can certify an entire shell empty or recover a physical word. An exact minimum also requires excluding every smaller positive shell.

## The weighted path graph

At dyadic scale \(Q\), put \(z_i=\lfloor Qc_ix_i/p+1/2\rfloor\) and give the digit edge integer weight \(e_i=Qc_ix_i-pz_i\).
The layered graph records energy and rounded score modulo \(Q\), retaining the guards from coarser scales.
At terminal residue \(u=\sum_i z_i\bmod Q\), add one closing edge of weight \(\operatorname{center}_{pQ}(pu-Qr)\).
The resulting score is congruent to \(Q(W-r)\bmod pQ\). Every physical solution survives and has a unique digit path.
Try every multiple \(T\) of \(pQ\) between the attained minimum and maximum path scores.
There are \(O(1+\min(n,B)/Q)\) such totals since at most \(\min(n,B)\) digits contribute rounding error.
One witness settles existence. An empty-shell certificate covers all totals, including nonzero carries. [Coarse graph and carry search](../code/experiments/native_coarse_path_hulls.py)

At each vertex, both path directions give an attained minimum, an attained maximum and a stride equal to the gcd of all score differences.
A singleton has stride zero. Shifts and merges compute these descriptors exactly. Intersect the prefix progression with the suffix progression reflected about \(T\).
An edge of weight \(w\) can survive only where its parent domain translated by \(w\) meets its child domain. Repeating this deletion preserves every path of score \(T\).
An integer in a surviving progression can still lack a physical completion. [Interval and stride peeling](../code/experiments/native_coarse_path_hulls.py)

## Counting and selecting by rank across a cut

For prefix counts \(F_v(y)\), take the **reflected suffix stride** and clip to the extrema of both sides.
For suffix counts \(G_v(z)\), take the reflected prefix stride and the corresponding extrema in suffix coordinates.
Along a forward edge, the parent suffix stride divides the child suffix stride, since the parent's suffix set contains the edge-translated child's set.
Thus pulling a predecessor count onto a child grid crosses an integer interval of consecutive query indices. The reverse direction has the same property. Singletons use point evaluation.

On a grid indexed by \(0\le j<N\), store the nonzero coefficients \(a_i\) of the order-\(k+1\) backward difference, extending the function by zero to the left. Then
\[
 F(j)=\sum_{i\le j}a_i\binom{j-i+k}{k}.
\]
A shift and stride change sends each knot to one query boundary and clipping contributes two more.
Within a piece the pullback has degree at most \(k\). Only a boundary and its next \(k\) grid points can have nonzero differences.
Evaluate those differences exactly, sum over incoming edges and apply the knot cap **after cancellation**.

Let \(I\) contain vertices with complete prefix profiles, requiring every predecessor to be complete. This is an order ideal.
If it includes the sink, its count at \(T\) is the answer. Otherwise every path leaves \(I\) on exactly one edge.
For an exit \(u\to v\) of weight \(w\) with a complete suffix profile, count
\[
 \sum_y F_u(y)G_v(T-w-y).
\]
The two grids meet in one bounded CRT progression. On each joint piece the product has degree at most \(2k\).
For length \(L\), summing the forward differences of the product at the left endpoint with weights \(\binom{L}{j+1}\) gives its exact sum.
Binary search on these cumulative counts selects the joining score. The two directional tables then rank or unrank the physical path.
A potentially feasible exit with missing suffix profile leaves a certified partial count. A zero count certifies emptiness only when every exit is resolved.
Arithmetic work is polynomial in graph size, \(k\), the knot cap and the bit lengths of scores and path counts. [Ranked counter and independent checks](../code/experiments/native_path_counts.py)

For \(n=8,p=337,\omega=191\), reverse order, \(Q=4,k=0\), and cap 24, neither full direction completed at \(B=6\).
Every fixed edge layer had a missing directional profile. Fourteen positive exit edges across layers 3 through 7 accounted for all 16 minima, and every lower shell was empty.
For \(n=64,p=(3^{64}+1)/2,\omega=3\), order \((1,2,\ldots,62,0,63)\), \(Q=1,k=0\), cap 16, the search counted all 128 signed rotations of \(3-X\) at energy 10 and excluded energies 1 through 9.
One completed seven-knot profile spanned exactly 1,144,561,273,430,837,494,885,949,696,429 grid positions. [Native fixtures](../code/experiments/native_path_counts.py)

## Bellman certificates and attainable prefix pins

Use the prefix stride clipped to the feasible interval. At vertex \(v\) assign a degree-\(k\) polynomial potential \(P_v\) in its integer grid index,
optionally adding one free indicator coefficient per pinned index. Normalize the sink value to one. At each raw score \(y\),
sum child values over precisely the edges for which \(y+w\) belongs to the child's grid.
For an upper certificate require \(P_v(y)\ge\sum P_{\rm child}(y+w)\) and a source value below one.
Backward induction bounds the integer completion count above, proving zero at the source.
Reversing the inequalities and requiring a positive source value gives a lower certificate. Following a positive child at each step recovers a path.

Child extrema split a parent grid into intervals of constant active edges. The parent prefix stride is divisible by the child prefix stride wherever multiple consecutive indices survive.
Cut at every applicable parent or translated child pin, isolating point indicators. Each remaining defect is an ordinary polynomial of degree at most \(k\) on integer indices.
Compute its forward differences at the left endpoint. Recursing on the first-difference polynomial gives monotonicity intervals, on which binary search locates every sign change.
This checks both signs on the full integer domain, including isolated zeros, in work polynomial in degree, coefficient bit length and the log of interval length.

For fixed pins these tests give an exact separation oracle for a rational LP. With \(d\) unknown coefficients and \(L\)-bit constraint entries,
standard determinant bounds supply a polynomial-bit box and a positive margin of size \(2^{-\mathrm{poly}(d,L)}\) whenever the strict source inequality is feasible.
A separation-based LP algorithm therefore has polynomial bit complexity for that fixed system. [Grötschel, Lovász and Schrijver, chapter 6](https://link.springer.com/book/10.1007/978-3-642-78240-4)
The replay uses Z3 on sampled inequalities, adds violated integer indices and verifies the final rational certificate on every interval.
Its default budget is 100 refinement rounds and a 3-second timeout per solver call. Reaching a cap returns `unknown`. [Exact separation and solver settings](../code/experiments/native_path_potentials.py)

If the sampled upper LP is infeasible, its finite dual supplies nonnegative weights on sampled parent indices.
A weight sends its full mass along **each** active outgoing edge. Inject one unit at the source. At each nonsink vertex, outgoing and arriving masses have the same moments through the local degree and agree pointwise at existing pins. Sink inflow is at least one.
The dual constraints follow by taking the transpose of the sampled Bellman inequalities, or by minimizing the source upper bound with sink fixed at one. Constant-per-vertex path bounds make this latter primal feasible.
The replay independently recomputes the rational masses and moment equalities using the actual graph.

Trace positive mass from the source. Reaching the sink supplies a physical witness.
Otherwise consider the first vertex with more arriving than outgoing mass at some index.
All earlier mass distributions agree pointwise, since their degree-zero moments agree and they have no deficit. Hence the deficient index has an attained physical prefix.
It is unpinned. Record that prefix and add its indicator. Each such refinement fixes a distinct physical prefix score at a vertex.
Their total number can be large. A quasipolynomial bound on the pins needed for an unrestricted input remains open. [Dual extraction and pin replay](../code/experiments/native_path_potentials.py)

For \(n=4,p=17,\omega=2,Q=2\), the replay excluded energies 1 through 4 and recovered \((2,-1,0,0)\) at energy 5. Its dual had 12 positive sites and sink mass 4.
An independent degree-2 lower potential recovered \((-1,0,0,-2)\). For \(n=4,p=73,\omega=10,B=2,Q=1\), one pin left the answer unknown.
Nine distinct replayed prefix pins certified emptiness with 31 sampled inequalities on 25 pieces covering 73 integer sites. [Bellman fixtures](../code/experiments/native_path_potentials.py)

## Interleaving high and low score bits

Use centered coefficients \(c_i=\operatorname{center}_p(A\omega^{\pi(i)})\) for a unit \(A\) and physical order \(\pi\).
Here a named raw target is an integer \(y\equiv Ar\bmod p\) between the attained extrema of \(W\). There are at most \(B+1\) targets.
Write \(h=\min(B,n)\), \(Q=2^i\), \(M=2^j\), and \(U_Q=\sum_i\lfloor Qc_ix_i/p+1/2\rfloor\).
At grid cell \((i,j)\) retain the exact energy shell with \(|pU_Q-Qy|\le hp\) and \(W\equiv y\bmod M\).
Both refinements nest because \(|U_{2Q}-2U_Q|\le h\). Every finer word survives its parent's prefix guards.
After backward trimming, the live groups are exactly the attained prefix triples of energy, rounded score and residue on surviving words. They are independent of which parent was used.

With at most \(K\) live groups per layer, the high child generates at most \((2h+1)K\) groups per layer and the low child at most \(2K\).
The initial centered row has width at most \((B+1)(2B+1)\). An overflowing cell blocks only routes through that cell. Its siblings remain eligible.
Once \(2QM>3hp\), every surviving word satisfies \(|W-y|<M\), hence \(W=y\).
There are \(O(\log^2(2+hp))\) cells per raw target. A witness or an empty cell is decisive for that target. Exhausting all routes at the cap leaves it unresolved.

At \(n=16,A=7\), both pure axes exceeded the same cap before the exact frontier on every raw lift of the winning shell.
For \((p,\omega)=(97,19)\), forward order and cap 26, a mixed route found \(-X+X^{12}+X^{13}\) at energy 3.
For \((1153,194)\), reverse order and cap 86, it found \(-X^2+X^5+X^6-X^{11}\) at energy 4.
All lower positive shells were certified empty. Exhaustive shell counts at the minima were 64 and 32 respectively. The fixtures were selected by search. [Canonical grid implementation](../code/experiments/native_carry_grid.py)

## Integer affine hulls of path moments

Lift an integer score \(s\) to \((s,s^2,\ldots,s^k)\). Translation by \(w\) is an integral affine transformation by the binomial identities.
Forward propagation computes one attained origin and the integer lattice spanned by differences of all attained prefix moment vectors.
Merge two incoming hulls by adjoining both difference lattices and the difference of their origins. Hermite normal form gives a basis with at most \(k\) rows.
Propagate backward from the moment vector of \(T\), translating by \(-w\). A score-\(T\) path forces the translated forward hull and the backward hull to intersect at every edge.
Delete the edge if the difference of origins lies outside the sum lattice. Repeat this pass with scalar interval and stride peeling. Every strict round removes at least one edge.

With \(n=8,Q=4,r=0\) and final exact-score enumeration disabled, \((p,\omega,B,k)=(113,35,4,4)\) gave edge counts \(100,51,39,0\).
For \((337,191,5,7)\) the counts were \(130,66,42,0\). Both are empty-shell certificates. Rational affine spans left 96 and 104 edges respectively.
A nonempty fixed point still needs an exact continuation or a witness. The fixtures leave open whether the required degree, profile width, pin count or grid cap fits a quasipolynomial budget on unrestricted inputs. [Integer hulls and rational controls](../code/experiments/native_moment_path_cut.py)
