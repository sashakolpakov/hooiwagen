# Exact raw readout by small extremal deviation or arithmetic width

A failed signed polynomial test need not leave an expensive raw target. On a written acyclic physical graph, two input tests can price a named raw target without building auxiliary residue counters. The first counts deviations from an extremal path. The second measures the summed cardinality of arithmetic-progression domains for the original score. The two tests can be tried on the same charts, with their failures charged.

## Count deviations before listing paths

For a layered graph with additive edge readings \(a_e\), fixed start \(s\), terminal \(w\), and target \(T\), compute the minimum suffix score \(l(v)\) from each vertex to \(w\). Delete vertices with no suffix. For an arc \(e:u\to v\) set
\[
                          d_e=a_e+l(v)-l(u)\ge0 .
\]
Every full path of original score \(T\) has total reduced cost \(D=T-l(s)\). If \(D<0\), the chart is empty. Compute the corresponding alternative for the maximum by negating all readings and the target.

A path with \(k\) positive-deviation arcs can be represented by those \(k\) arcs in layer order, with zero-deviation gaps between them. Compute the least total reduced score at each vertex and each attainable count \(k\). This is an exact additive dynamic program on the layered graph, with one small counter through its depth. Nonnegative charges permit discarding totals above \(D\). Let \(h\) be the largest recorded count ending at the terminal through \(D\). Then any exact target path has at most \(h\) positive deviations. An empty terminal directory proves no match. The two extremal gauges can be compared using these paid bounds. Neither one needs a favorable choice of sign in advance.

If \(h\) is affordable, enumerate all ordered lists of at most \(h\) positive arcs with total deviation \(D\). Gaps may contain arbitrarily many zero-cost paths. Count or supply one such path by dynamic programming on the zero-deviation subgraph between the named endpoints. Each exact-target path has exactly one such ordered list, so the combined counts are exact. With canonical physical digits, prefix pins can be imposed on the same source and these counts prepare the physical law directly. The cost is \((1+|E|)^{O(h+1)}\) and polynomial bit arithmetic, independent of the numerical value of \(D\). One can also encode a small set of recurrent positive charges by their multiplicities. Enumerate only arcs outside that set and keep a bounded vector of counts for the recurrent charges in the gap transfers.

On a sign cube this gauge resolves the nearest extreme by a particularly simple small subset problem. With free signed magnitudes \(a_i=|w_i|>0\) and fixed contributions removed, the positive extreme is \(S=\sum_i a_i\). A target \(T\) is obtained by switching a subset of magnitudes summing to \((S-T)/2\). The largest possible size of that subset is bounded by the number of smallest magnitudes whose total stays within the deficit. The negative extreme gives the other orientation. This condition is visible on the written chart even if raw energies or fitted signed inertia are uninformative. A central target can have many deviations in both gauges.

## Propagate compact arithmetic domains and then pay the exact width

For any finite nonempty integer score set, retain its arithmetic hull determined by its minimum, maximum and gcd of score differences. A singleton has zero gcd. Translation and hull of a union are computable from these summaries. This supplies raw forward and backward hulls without storing the prefix scores. Their intersection after reflection at \(T\) gives a containing progression \(D_v\) for the prefix scores of all actual target paths through \(v\). This start uses the same raw arithmetic hulls as an edge-feasibility pass. [Progression separators](NATIVE_AP_EDGE_SEPARATORS.md)

Refine the domains themselves. In the forward sweep replace \(D_v\) by the hull of
\[
                 \bigcup_{e:u\to v}\bigl((D_u+a_e)\cap D_v\bigr).
\]
In reverse replace \(D_u\) by the hull of the analogous intersections \(D_u\cap(D_v-a_e)\). Intersections are two integer interval bounds and generalized CRT. Every exact-target path remains. A hull of subsets of one old progression is still contained in that older progression. The progression domains, including their cardinalities, therefore shrink monotonically. This refinement can move endpoints or increase a gcd even when it removes no physical edge.

After any charged number of sweeps measure
\[
                          K=\max_i\sum_{v\in V_i}|D_v|.
\]
All sizes come from the first point, last point and stride of a progression. When \(K\) is affordable, run the ordinary additive transfer on keys \((v,x)\) inside these raw domains and accept only score \(T\). The DP constructs exact reachable keys and counts, so holes filled by an arithmetic hull cannot introduce a fictitious path. A stored predecessor supplies an actual word. At a fixed prefix the same domains remain a sound upper bound, so the same width gate pays conditional prefixes. For local weights or a fixed additive moment packet, replace unweighted counts by that original transfer. The bound is on paths unless the input has a canonical physical path or already prices history erasure.

Each preflight sweep uses \(O(|E|)\) integer progression operations. An arbitrary polynomial bound on the number of sweeps is enough for soundness. There is no need to wait for convergence. Charge every refused chart. If the gate stays large then a residue-based, finer-domain, or other fallback still needs its own price. [Delayed modular width](ACTIVE_MODULUS_LOCAL_ALPHABETS.md)

## Native measurements

At \(n=8,p=113,\omega=35\), compute the native LLL cap five, then select the five largest magnitudes of the centered input row. The acquired sites are \(1,3,5,6,7\), exactly the occupied sign cube in the signed-response counter. Their absolute readings are \(35,48,40,44,42\). The positive extreme is 209. The first candidate carry in decreasing absolute order is \(+113\). It requires a flipped-magnitude sum of 48, below the sum 75 of the two smallest magnitudes. Only the site of magnitude 48 can flip. The replay computes the general deviation certificate in 57 reduced-cost updates, six charged tuples and seven zero-gap offers. It outputs
\[
                          (0,1,0,-1,0,1,1,-1).
\]
This route selects both the support and carry before the original membership check. The LLL incumbent already has energy five. The independent purpose of the extremal readout is to recover the occupied chart despite the failed signed response. For a full minimum certificate the replay also checks every raw carry at each grade one through four. All eight exact raw-target charts are empty with a total of 2,423 hull and exact transfer updates. A separate original half-ball audit verifies the result. [Occupied signed counter](SIGNED_PREFIX_CUBE_LIMITS.md)

At the first rounded overflow for \(n=16,p=47809,\omega=21588,B=8\), keep the five original terminal charts. Permit four propagation sweeps per chart and use raw width cap 100. Four charts fit. They count 12 genuine paths and output two antipodal physical witnesses. The fifth chart stays unresolved at upper width 79,193. The preparation pays 112,827 initial hull arc updates, 386,624 propagation arc tests and 162 exact raw transitions, with no auxiliary-prime pass. Zero, one and two sweeps give no lift at that cap, and three sweeps still count zero affordable genuine paths. The four-sweep route recovers a genuine word at the independently audited minimum grade. Complete shell counting needs the remaining chart or another coverage argument. In particular these figures compare a useful partial readout to the larger delayed modular preflight, which counted the entire shell.

At \(n=16,p=641,\omega=160,B=4\), the initial raw hulls alone fit the same width cap on all three charts. They count all 96 true paths with maximum width 59, 5,668 initial hull updates and 694 exact transitions. The separate original audit excludes lower grades. These controls establish input-selected arithmetic readout in the indicated cases, with no uniform bound on deviations or raw width across native inputs. [Replay](../code/experiments/raw_deficit_escape.py)
