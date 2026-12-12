# Canonical assignments in a midpoint pair transfer

Fix an integer guide \(g\), a requested physical difference grade \(B\), and two integer caps \(H_L,H_R\). Require \(x_i\) to be an adjacent integer rounding of \(g_i/2\). The companion is \(y=x-f\). Any existing pair with \(q(x)\le H_L,\ q(y)\le H_R\) can be replaced by a canonical one with the same physical \(f\). Thus it keeps the original coefficient grade and native prime equation. Signed bucket counts on the canonical source count its actual canonical records, which can be fewer than the multiplicity of the original pair source. [Exact signed counts with the original multiplicity](FOLDED_MIDPOINT_MARKERS.md)

## Remove sorting redundancy at fixed physical difference

Use the baseline \(b_i=\operatorname{sgn}(g_i)\lfloor|g_i|/2\rfloor\), with \(\operatorname{sgn}(0)=1\). At an odd site an upper move adds \(\operatorname{sgn}(g_i)\) to its baseline digit. It increases \(q(x)\) by \(a_i=|g_i|\) and saves
\[
                 s_i(f)=2\operatorname{sgn}(g_i)f_i-a_i
\]
in \(q(x-f)\).

Group the odd sites by \(a_i\). For a fixed number \(k_a\) of upper moves in one group, its optimal choice takes the \(k_a\) largest savings, with ties in physical index order. An exchange of two equal-cost upper moves proves this, without knowing the native syndrome. For a fixed \(f\), put one selector on each group's chosen suffix or prefix in this order. A selector is either empty or its last chosen pair \((f_i\operatorname{sgn}(g_i),i)\). The latter selector pins the named physical difference digit and makes all group's local \(x_i\) deterministic functions of \(f_i\). It is unique for the selected top set.

Process one whole group at a time in the additive transfer. Guess its selector on entry, then discard that selector on exit. Only one such control is live, of numerical width \(O(n(1+\sqrt B))\). The physical energies of \(x,x-f,f\) are additive. One can also carry any already written scalar score or modulus. This prices all combinations of the local selectors without multiplying their control widths. It leaves one record per feasible pair of a physical \(f\) and a vector of group cardinalities. A late state can still need a large original-residue counter if an exact native contraction is required.

The number of different group-cardinality records for one \(f\) is at most \(\prod_a(1+m_a)\) with \(m_a\) the group sizes. It is polynomial for a constant number of odd magnitudes. Without that restriction it is \(\exp(O(q(g)^{1/3}))\). Indeed \(\sum_a a^2 m_a\le q(g)\), and for any \(\lambda>0\) the sum of the logarithms is at most
\[
 \lambda q(g)+\sum_{1\le a<1/\sqrt\lambda}\log(1/(\lambda a^2))
    = \lambda q(g)+O(1+1/\sqrt\lambda).
\]
The first inequality maximizes \(\log(1+m)-\lambda a^2m\) over real \(m\ge0\). The last sum is bounded by the integral of its decreasing summand. Optimize \(\lambda\) at order \(q(g)^{-2/3}\) for \(q(g)\ge1\). Thus a source can lose exponential duplication while still covering every physical word of the guide chart.

### Keep a prescribed site order with mixed costs

Let \(A=\max_i a_i\) over odd sites, and put \(C=H_L-q(b)\). Only strictly positive savings are useful for minimizing the right energy. At a fixed \(f\), sort those sites by decreasing \(s_i(f)/a_i\) with an index tie rule. The floor of fractional greedy takes the prefix \(G_f\) before the first item that would exceed \(C\), or all positive items if they fit.

Some optimum integer selection \(O_f\) differs from \(G_f\) in at most \(2A\) sites. Choose an integer optimum nearest in symmetric difference. When there is a stopping item, the two used weights are both within \(A\) of \(C\). This holds for the integer optimum because any unchosen positive item would improve it if the full weight of that item fit. The two sides of the symmetric difference are weighted by \(+a_i\) on \(O_f\setminus G_f\) and \(-a_i\) on \(G_f\setminus O_f\), so their total is in \([-A,A]\). Any nonempty zero-sum subcollection would give a weight-preserving exchange into \(G_f\). Its saving does not decrease because all the removed integer-optimal items lie behind every newly included greedy item in ratio order. The exchange would reduce symmetric difference, a contradiction. The signed weights can be ordered with partial sums in \([-A,A]\) by taking excess from the other sign until one sign is exhausted, then finishing monotonically to the bounded total. More than \(2A\) items give two equal partial sums and a nonempty zero-sum subcollection. If all positive items fit, greedy is already optimal.

The actual fractional pivot is discovered by guessing its site and difference digit, or declaring that all positive items fit. Its exact ratio is then known. At each site the greedy decision is a local comparison to this pivot with the prescribed tie order. An additive counter verifies the defining condition \(q(b)+\sum_{i\in G_f}a_i\le H_L<q(b)+\sum_{i\in G_f}a_i+a_{\rm pivot}\). Try all sets of at most \(2A\) exceptional sites and flip those greedy decisions. Reimpose both original energies on the final assignment. This yields a covering source in any original site order, with \((1+n(1+\sqrt B))^{O(A+1)}\) arms and a fixed number of additive counters per arm. It is useful when a separate tensor or carry constraint precludes reordering the sites by guide magnitude. It prices here the coverage and the physical transfer, leaving the original native filter and any projection deduplication as separate costs.

## One odd magnitude gives one canonical pair

When all odd sites have one magnitude \(a\), the left budget permits at most \(k=\lfloor(H_L-q(b))/a\rfloor\) uppers. A negative \(k\) rejects the chart, and \(k=0\) just fixes the baseline. For larger \(k\), take the \(k\) highest positive savings, or all positive savings if there are at most \(k\). This is the exact global minimum of the right energy over every rounding through the left cap. Ties use the same fixed site order.

For a residue-free count, use two disjoint types of arm. The first chooses all beneficial sites locally and requires their count to be at most \(k\). The second guesses the last selected site and digit, requires exactly \(k\) selected sites and at least one unselected beneficial site, and applies the resulting threshold locally. The guess is the unique last selected entry of the actual sorted list. Both arms retain the true difference grade and right energy cap, and the left budget follows from the count. Hence a small-counter transfer counts the distinct represented physical differences exactly without spending an original-residue counter. It also counts on pinned physical prefixes, with the old threshold still applied at pinned sites.

For a literal joined computation, split the actual physical coordinates at any fixed point, and enumerate each half-difference only once. Its record contains the original residue, its physical grade, its right baseline energy, and its \(k\) strongest positive savings with sites. Prune the half if even its individual minimum right energy exceeds \(H_R\). Joining original opposite residues and complementary grades, find the best \(k\) savings in the union of the two retained lists. No savings dropped within a half could enter the joint best \(k\) under the common tie order. The resulting right energy is therefore exact, and the two physical halves are immediately available. A further named opposite search is unnecessary in this literal join. Its original-residue maps can still grow exponentially on dense input.

## Degree-sixteen work comparison

The input \(n=16,\ p=4166689,\ \omega=3129791\) gives an exact-Gram LLL incumbent of energy 15. Try guide orbit representatives through energy 16 by a fixed lexicographic order, trial grade 14, and both caps 7. All five input guides have a single odd magnitude, so the exact single-pair rule applies. The first three charts are empty and the fourth produces one verified minimum. An independent original-ball enumeration verifies global minimum 14 and 32 physical minima. The timed transfer uses the input incumbent and never sees the independent list.

| Guide | Canonical half records | Original signed-transfer half states | Canonical ambient words | Original ambient pairs |
| --- | ---: | ---: | ---: | ---: |
| 1 | 77,686 | 212,104 | 6,052,466 | 25,873,876 |
| 2 | 87,958 | 263,480 | 8,744,788 | 50,593,900 |
| 3 | 88,995 | 283,274 | 8,744,788 | 50,593,900 |
| 4 | 74,280 | 204,279 | 6,052,466 | 25,873,876 |

Through the first hit the canonical transfer visits 509,878 half prefixes, retains 328,919 half records and checks 38 exact-key joins. The original signed transfer retains 963,137 terminal half states over the same four guides. In a local run the two transfer-and-merge times were 1.162 and 1.823 seconds, respectively, excluding the shared independent certification and the supplementary ambient count diagnostics. Actual timing depends on the environment. A uniform ambient state in the fourth chart would have native mass \(1/6{,}052{,}466\), improved from \(1/25{,}873{,}876\) for the original paired state. The improvement is a finite work and normalization comparison. It does not bound native mass or half-width on all inputs. [Replay](../code/experiments/canonical_midpoint_pair_join.py)
