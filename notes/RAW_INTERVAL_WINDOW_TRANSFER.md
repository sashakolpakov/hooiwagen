# Keep holes in the exact target's local score domains

An independent product of local choices also admits [target-conditioned join trees](TARGET_ARITHMETIC_JOIN_TREES.md), which choose a tree and an exact join rule from measured score domains.

Fix a written layered graph and a named integer target \(T\) for its additive arc score. At vertex \(v\), start with the arithmetic hull of every prefix score and intersect it with the reflection of the suffix hull about \(T\). These hulls track a minimum, maximum and gcd of score differences without listing actual scores. Every path to \(T\) has its prefix score in this initial domain \(D_v\). [Single-progression preflight](RAW_TARGET_DEFICIT_ESCAPE.md)

A single progression can contain a large gap between two small clusters of feasible scores. Fix an input budget \(K\) and retain up to \(K\) intervals in each vertex's existing progression coordinates. The code permits lower-dimensional domains such as a singleton. Each interval stores integer endpoints and stride. It represents a set of potential scores, with no assumption that its interior scores are attained.

## Refine by graph edges while preserving every valid path

For a forward update at \(v\), translate the domain at each incoming tail by the actual arc score and intersect it with every old interval at \(v\). Use the exact noncoprime CRT and interval bounds for each intersection. Take the union of these pieces. In a backward update use outgoing arcs and the opposite translation. Every actual path of score \(T\) still contributes an intersection on every arc it traverses.

An intersection can be sparser than its old destination interval. If it has at most \(K\) points, keep those points separately. Otherwise use its first and last points on the destination stride as a safe containing interval. Inside each old interval, merge overlapping or adjacent pieces. Reserve one new interval for each nonempty old interval. Use the remaining budget at \(v\) on the largest gaps measured in their stride positions. Fill the other gaps within their respective old intervals. This minimizes the total number of represented positions among covers obtained by filling gaps in the current pieces while retaining all old gaps. There is no numerical scan across any gap.

Every update produces a subset of the old domain and still contains every genuine prefix. Coarsening cannot cross an old hole. If the current lists hold at most \(K\) intervals, each arc requires at most \(K^2\) pair tests and generates at most \(K^3\) pieces. A fixed number of passes costs polynomial time in graph size, \(K\), and the bit length of the scores. The proof of correctness holds after any number of sweeps. A budget can stop without waiting for stabilization.

## Count and unrank conditionally on the measured width

Measure
\[
             W=\max_i\sum_{v\ \text{at layer }i}|D_v|.
\]
Compute each \(|D_v|\) by interval division. If \(W\) fits the cap, run an exact transfer on states \((v,z)\) reached from the input with \(z\in D_v\). Keep the actual integer update of \(z\), and accept exactly \(z=T\) at the terminal. The interval lists are containing domains, so no true path is lost. Each accepted path satisfies the original exact equation. The transfer costs \(O(|E|WK)\) elementary tests on integers of polynomial bit length. A backward pass gives exact suffix counts on reached states. Unranking chooses the outgoing arcs by these counts and retains their original physical digits.

A deterministic physical digit graph and an unambiguous chart assignment make this an exact uniform physical preparation. A word determines its path and chart, so its rank can be computed again from those same counts and erased coherently. An ambiguous graph counts derivations and needs its own multiplicity correction. The method still needs a different price or cut when the measured width stays large.

The counting step also accepts written positive rational arc weights. The support and width calculations are unchanged. If the weights of all admitted histories of each represented word sum to one, the weighted terminal count is the number of distinct words. The same identity holds after pinning a physical prefix on every history. In that case use these integer prefix totals to rank and unrank the physical words, charging each pinned-graph transfer under the same width bound. A common denominator divides the product of written arc denominators on a layered acyclic graph. The weight arithmetic therefore has polynomial bit length in the compiled graph and its weights. This extension needs an actual multiplicity correction on the written graph.

Several written terminal targets can share a transfer. Add one common final vertex and an arc of score \(-T\) from every specified pair \((v,T)\) into that vertex. Use named target zero at the common vertex. For each prefix reaching the old final layer, the required total selects at most one of these new arcs, provided the pairs were distinct. This preserves exact physical counts and lets all terminal branches share the initial hull computation. Combining can enlarge the local domains. The same width measurement decides whether to use the combined graph or separate ones.

## Exact native and large-height checks

The [replay](../code/experiments/raw_interval_window_transfer.py) obtains its grade ceiling from ordinary native LLL. For each grade it uses the established rounded source, then applies the exact-target transfer above at the first paid overflow. With two intervals per vertex, at most four sweeps, and final width cap 100, it certifies the following before the independent original half-join audit.

| Native input | LLL ceiling | Certified minimum | Exact shortest words | Maximum final width |
|---|---:|---:|---:|---:|
| \(n=16,p=47809,\omega=21588\) | 9 | 8 | 32 | 20 |
| \(n=8,p=353,\omega=36\) | 6 | 6 | 16 | 8 |

At \(p=47809\) the rounded source certifies grades one through five empty. The new interval transfer certifies grades six and seven empty and returns exact chart counts \(20,6,0,0,6\) at grade eight. The previously refused first chart has initial arithmetic width 117,528 and final width 20. On the grade-eight charts the code pays 112,827 hull arc updates, 42,248 interval intersections and 1,149 exact transition tests. The earlier modular preflight on the same grade had 12,387,548 unary updates across attempted products. These counters measure different operations and exclude the common rounded-source construction. The new trace does not form a prime-bank table. It unpacks every shortest rank and independently verifies the entire shell. [Earlier modular preparation](ACTIVE_MODULUS_LOCAL_ALPHABETS.md)

The shared-terminal replay uses four intervals per vertex, cap 100 and the same four sweeps. It also certifies all lower grades and all 32 ranks. At grade eight its measured width is 32 and it pays 27,626 hull arc updates, 62,524 interval intersections and 1,032 exact transition tests. On this input sharing removes most repeated hull work at the cost of larger covers.

For an explicit large-height separation, use four binary arc choices with score increments \(H,1,-1,-H\) when selected, and target zero. At the middle the actual compatible prefix scores are \(0,1,H,H+1\). A single arithmetic hull has width \(H+2\); repeated single-progression updates leave the gap filled. The two-window transfer recovers all four paths with maximum width four also at \(H=2^{160}\). This verifies the reason for keeping holes without implying a general bound on the number of holes needed for a native source.
