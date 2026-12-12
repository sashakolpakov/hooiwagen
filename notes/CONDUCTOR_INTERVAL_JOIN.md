# Exact residue joins down the conductor tower

Let \(n\) be a power of two, \(p\) an odd prime, and \(\omega\in\mathbb F_p^*\) of order \(2n\). We seek the least positive squared coefficient energy of an integer word \(x\in\mathbb Z^n\) with \(\sum_i x_i\omega^i=0\) in \(\mathbb F_p\). Both algorithms below return an actual shortest word. They query attainable residues under the even/odd conductor split without building the full residue table. Their total costs depend on the number of steps needed to join the two children, including queries that certify emptiness. [Native prime family](RAMIFIED_BLOCK_TRANSFER.md)

For a set of coordinate indices \(V\) in its inherited order, define
\[
 A_V(e)=\left\{\sum_{i\in V}x_i g\omega^i\bmod p:
                 \sum_{i\in V}x_i^2=e\right\}.
\]
Here \(g\ne0\) is one common multiplier. At each node split the indices in alternating positions into \(V_0,V_1\). For each \(0\le u\le e\) the corresponding two residue sets are \(A=A_{V_0}(u)\), \(B'=A_{V_1}(e-u)\). Interleaving two witnesses adds their physical residues and energies. At a leaf the only possible digits are \(\pm\sqrt e\) when \(e\) is a square.

Query the root for residue zero at energies \(1,2,\ldots\) up to the first hit. A cap \(B\) can be supplied, or constructed by choosing the least integer \(s\) with \((s+1)^n>p\). Two distinct words in \(\{0,\ldots,s\}^n\) have the same residue, so \(B=ns^2\) suffices. If \(k=\lceil\log_2(p+1)\rceil\le n\), binary words on the first \(k\) positions give \(B=k\). For \(n=1\) the answer is directly \(p^2\). Dependence on the numerical cap is displayed below. In the native family \(p\asymp2^{n/4}\) the cap is \(O(n)\).

## One common residue order

An interval decision returns a word whose physical residue lies in its target, or certifies emptiness. An interval in the cyclic order uses at most two ordinary intervals in \([0,p-1]\). A successor query asks for the least attainable value of \(\pm r+c\bmod p\) in an ordinary interval. Pulling back this interval uses at most two physical intervals. If the initial test returns a value \(z\), halve the range below \(z\) to test whether there is an earlier value, retaining its witness whenever it exists. The remaining range halves at each step. This constructs the exact successor, or certifies its absence, in \(O(1+\log p)\) child interval decisions.

Fix a parent target \([L,L+w]\subseteq[0,p-1]\) and an energy split. Write \(C=L-B'\bmod p\) in the ordinary order. We need \(c\le a\le c+w\) for \(c\in C\) and \(a\in A\cup(A+p)\). Only \(a\le p-1+w\) is relevant. Start at the least \(c\in C\), and let \(a\) be the least lifted value in \(A\cup(A+p)\) at least \(c\). Missing successors certify exhaustion. If \(a\le c+w\), return the two witnesses. Otherwise take the least \(c'\in C\) at least \(a-w\). All skipped starts have windows ending strictly before the first attainable \(a\). If \(c'\le a\), return this pair. Otherwise continue from \(c'>a\). On a continuing miss the start increases by at least \(w+2\). The number of rounds on this split is therefore at most
\[
 1+\left\lfloor\frac{p-1}{w+2}\right\rfloor .
\]
The proof also applies to empty parents and to the terminal unsuccessful successor test. Each successor is priced by the same recursion at the child.

Let \(H_j\) be the maximum rounds per energy split at conductor depth \(j\) over the entire search through the stopping shell, with empty and unsuccessful child queries included. Put \(d=\log_2 n\), and let \(S\) include the input encoding and \(n\). There are at most \(B+1\) energy splits per interval decision and \(O((1+H_j)(1+\log p))\) child interval decisions per split. Charging the root energies too, a deterministic bit bound, valid without caching, is
\[
 (1+B)\operatorname{poly}(S,\log(2+B))
 \prod_{j=0}^{d-1}\big[C(B+1)(1+\log p)(1+H_j)\big].                 \tag{1}
\]
Here and below \(C\) denotes an absolute constant. Witness assembly and bit arithmetic contribute a polynomial factor per operation. On native inputs a uniform quasipolynomial bound on the \(H_j\) encountered would give quasipolynomial total time. The elementary width bound above still allows order \(p\) rounds on a singleton.

## Changing the order at each node

Carry the exact parent target as a modular box
\[
 J=c+\sum_{i=1}^q s_i[0,w_i]_{\mathbb Z}\pmod p .
\]
At an energy split choose any unit \(g'\in\mathbb F_p^*\) and order the residues by the integer representative of \(g'r\). A cell in this order, with keys \([l,h]\), is the progression \(I=(g')^{-1}l+(g')^{-1}[0,h-l]_{\mathbb Z}\). Starting at the full cell, perform the following tests.

1. Query \(A\cap I\). If empty, discard the cell. Otherwise retain an actual left witness at \(a\).
2. Query \(B'\cap(J-a)\). A hit gives a word for the parent by interleaving. A miss discards a singleton cell.
3. In a larger cell query \(B'\cap(J-I)\). An empty result discards the entire cell. Otherwise bisect its key interval and examine both halves, stopping on a verified hit.

Indeed \(B'\cap(J-I)\ne\varnothing\) is equivalent to \((J-B')\cap I\ne\varnothing\). Thus each discarded cell excludes every possible left residue in it. Bisection covers the full order and terminates. Left targets have at most one generator, \(J-a\) only translates the target, and \(J-I\) adds at most one generator. Starting at the root singleton, targets at depth \(j\) have rank at most \(j\). These claims hold for unrelated choices of \(g'\) at different nodes. The CLI accepts an explicit list of orders and cycles through it by depth.

There is a sufficient bound expressible in terms of the two attainable sets. Let \(D=J-B'\), and color the points of \((A\setminus D)\cup D\) according to these two disjoint sets. Let \(h\) count changes of color in the chosen *linear* key order. A cell which divides contains a point of \(A\setminus D\) from the failed exact test and a point of \(D\) from the successful relaxed test. Disjoint dividing cells at a fixed bisection depth must contain distinct color changes. Thus the algorithm visits at most \(1+2h\lceil\log_2 p\rceil\) cells per split. This argument includes shared residues of \(A\) and \(D\), since the exact test returns immediately upon choosing such an \(a\). The actual number of visited cells can be smaller.

At a physical leaf test at most two known residues \(r\). With ordinary representatives of \(c,s_i,r\), membership is bounded integer feasibility
\[
  c+\sum_{i=1}^q s_i k_i=r+pz,\qquad 0\le k_i\le w_i .
\]
The range of \(z\) follows by taking extrema of the left side. A nonzero axis of width at least \(p-1\) already covers the field. After recognizing that case and reducing the steps modulo the prime, each coefficient and bound has \(O(\log p+\log(q+2))\) bits. Kannan's integer programming algorithm prices this problem in \((q+2)^{O(q+1)}\operatorname{poly}(\log p)\) bit operations. An integer representation, if wanted from a feasibility-only solver, follows by binary search on each bounded coordinate. [Kannan, *Minkowski's Convex Body Theorem and Integer Programming*](https://doi.org/10.1287/moor.12.3.415)

Let \(K_j\) bound cells visited per energy split at conductor depth \(j\), including failures. Each cell uses at most three recursive child decisions. For prescribed, efficiently computed orders, a total bound is
\[
 (1+B)(d+2)^{O(d+1)}\operatorname{poly}(S,\log(2+B))
 \prod_{j=0}^{d-1}\big[C(B+1)(1+K_j)\big].                          \tag{2}
\]
The integer programming factor appears once along a path, at the leaf.

An explicit menu of at most \(M_j\) units may be tried at each level with a cell cap \(K_j\) per trial and energy split. Charge menu generation, and multiply the depth-\(j\) factor in (2) by \(\max(1,M_j)\). Each trial returns a word, a proof of emptiness, or *undecided* upon a cap or an undecided child query. Try the next order on an undecided split. Exhausting the menu without a decision leaves that split undecided. A parent with no hit can certify emptiness only if every split is certified empty. An exact minimum needs lower shells certified empty as well as a witness on its stopping shell. A sufficient promise is that a menu trial at each required split completes under budget, with its actual recursively selected witnesses and all the subsidiary decisions needed by that trial. Cheap orders just at the root, an existential choice of favorable left witnesses, or only the successful branches do not establish this promise. For unconditional exactness one can instead keep the complete bisection as a fallback and charge its actual cost.

## Replays and scope

The fixed-order solver uses interval queries down to individual digits. The varied-order solver reconstructs modular-box coordinates at a leaf. In rank one this takes one modular inverse. In rank two it counts interval hits on a modular arithmetic progression using two Euclidean floor sums and locates a hit by binary search in \(O(\log^2 p)\) arithmetic operations. In rank three it first tries two-dimensional slices. It uses Z3 integer linear arithmetic for remaining cases, checks each returned integer representation, and treats an undecided solver response as an error. The theoretical bound (2) uses Kannan's algorithm. [Conductor search](../code/experiments/conductor_interval_join.py) [Modular box arithmetic](../code/experiments/modular_box_join.py)

| \((n,p,\omega)\) | Minimum energy | Max fixed-order rounds by depth | Varied orders by depth | Max bisection cells by depth |
|---|---:|---|---|---|
| \((4,17,2)\) | 5 | 3, 2 | 3, 5 | 15, 15 |
| \((8,17,3)\) | 3 | 4, 4, 2 | 1, 3, 5 | 23, 15, 15 |
| \((8,337,191)\) | 6 | 14, 5, 2 | 1, 3, 5 | 91, 47, 35 |

The degree-four varied run uses common physical multiplier \(g=7\). The other runs use \(g=1\). At \((8,337,191)\) bisection returned \((0,1,0,0,0,2,-1,0)\). Independent integer shell enumeration certified the five smaller positive shells empty and counted 16 native words at energy six. The bisection maxima in its row were all attained on failed splits. The leaf computations included 39,454 rank-two and 28,836 rank-three modular membership tests.

The varied solver passed all 14,161 cyclic interval decisions through energy six at all nodes of \((4,17,2)\), and all 26,010 such decisions through energy five at all nodes of \((8,17,3)\). A separate audit checked 1,056 translated modular box decisions, in which query targets already had multiple generators. It compared each result with ordinary coefficient shell enumeration and checked returned words in their original coordinates. These checks exercise wrapped intervals, unoccupied targets and independent residue orders. It remains open whether one can choose orders at bounded total cost that keep all required joins quasipolynomial on the native prime family.

## Random orders at an empty shell close to the minimum

Write \(n=2m\), let \(\mu\) be the native minimum squared energy, and put \(t=\lfloor(\mu-1)/2\rfloor\). Suppose \(t/m\) is bounded away from zero and one. Split the physical coordinates into two prescribed halves. At the energy split \((t,t)\) the first half's residues and the negatives of the second half's residues are disjoint. A shared value would produce a nonzero word of energy \(2t<\mu\).

Each color has at least \(L=2^t\binom mt/(m+1)\) distinct residues. Indeed, two different words of energy \(t\) giving the same residue have difference of squared length at least \(\mu\), so their inner product is strictly negative. At most \(m+1\) such vectors can occur in one fiber. Otherwise an affine dependence gives equal convex combinations with disjoint supports and negative mutual inner product, whereas the common point has nonnegative squared length. Counting just the words with \(t\) signed unit coefficients gives the bound.

Apply a uniform common nonzero multiplier and, temporarily, an independent uniform translation. Every pair of distinct residues has a uniform pair of distinct images. Partition the circle into \(K=\lfloor L^{3/4}\rfloor\) bins of almost equal size. In each bin the expected count from either color is at least a constant times \(L/K\), and its variance is at most its mean by pairwise negative covariance. Chebyshev's inequality bounds the chance of missing that color by \(O(K/L)\). With probability \(1-O(K/L)\), at least half the bins contain both colors, by Markov's inequality on the number of deficient bins. These bins force distinct color changes. The number of cyclic changes is translation invariant, so the same probability bound holds over the multiplier alone.

Here \(L=\exp(\Omega(n))\). At this empty split the fixed-order successor search at width zero must traverse exponentially many alternating runs, and an interval certificate separating the two colors needs exponentially many arcs. This conclusion holds simultaneously for a quasipolynomial number of marginally uniform multipliers by a union bound. It applies to the balanced split in a search that checks the empty shell \(2t\). Choosing orders from the input, bypassing that shell, and selecting only the winning branch require separate analysis. [Circular-interval certificates](CYCLIC_ARC_TARGET_CUTS.md)
