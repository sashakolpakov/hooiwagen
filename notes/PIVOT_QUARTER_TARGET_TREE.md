# Exact pivot projections from quarter target bins

Reserve the two sites of the fixed antipodal native pivot in degree \(n=2m\). The rotation coverage theorem gives at least one representative of each nonzero orbit with left arm energy at most \(\lfloor(E-1)/2\rfloor\), right arm energy at most \(\lfloor E/2\rfloor\), and a nonzero pivot pair. Here \(E\) is the tested exact total energy. Both arms lie in copies of the same half chart, with the right labels multiplied by \(\omega^m\). Use this geometry before pricing either full half catalogue. [Fixed Gaussian pivot](FIXED_GAUSSIAN_PIVOT.md)

## Acquire quarter keys only as their grades are requested

Split each half into two written coordinate chunks. At a local exact grade, acquire attained modular scores on that chunk, with one physical witness per distinct score. Each score is represented in \([0,p-1]\). Use the right-arm field scaling on the quarter keys rather than on a full half sum. The right quarter witnesses are copied with their site indices translated by \(m\). Retain an exact local grade only when some tested pivot and grade split requests it. Exact-grade prefix generation and the repeated work on smaller grades count toward this preparation.

For one pair of half grade splits, call the two smaller quarter key sets \(A,C\) and the other two \(X,Y\). The smaller side of a half is chosen by its actual attained quarter cardinalities. For each allowed nonzero pivot with field score \(b\), and for short anchors \(a\in A,c\in C\), the needed payload target has the form
\[
                    T=(-b\bmod p)+jp-a-c,\qquad j=0,1,2,3 .
\]
Four lifts suffice because the four quarter representatives sum to an integer between zero and \(4p-4\). There is no height-dependent list of half carry states.

Write the hull of each payload set using its actual minimum, maximum and difference gcd. Their sum is in the Minkowski arithmetic hull with the sum of the endpoints and the gcd of the two strides. For each pivot, short left anchor and integer lift, binary-search the admissible interval in the sorted \(C\) keys. Test the hull stride on the remaining requests. Keep the attained request list \(Z\), recording a physical pivot and both short anchors for each \(T\). These reference supports are disjoint from both payload supports. Equal requests in the same grade, split and payload view can be merged when only one physical witness is required. Individual pivot offers, request interval probes, short pairs and group construction all have their own charge.

The residual problem is exactly
\[
                            x+y=z,\quad x\in X,\ y\in Y,\ z\in Z .
\]
None of the three tapes contains a full half catalogue. The first two contain quarter labels, and the last contains only obligation scores from smaller chunks and the pivot. A large number of short-anchor requests can still make the source too expensive. The measured request and bin budgets below remain conditions.

## Bidirectional exact score bins

Sort the three attained tapes. A bin is a triple of index intervals, one per tape. Its extrema are actual endpoint keys. Its difference gcd can be read from a range-gcd table on consecutive key gaps. This table costs \(O(N\log(N+1))\) storage and work for \(N\) attained local keys, with no numerical \(p\) factor.

For a bin with actual endpoint intervals \(I_X,I_Y,I_Z\), clip each tape by the addition equation:
\[
        X\leftarrow X\cap(I_Z-I_Y),\qquad
        Y\leftarrow Y\cap(I_Z-I_X),\qquad
        Z\leftarrow Z\cap(I_X+I_Y).
\]
These are index clips by binary search. After any number of sweeps, reject if one tape is empty or the sum of the two payload hulls cannot meet the target hull. The latter test is exact for the containing progressions. These tests preserve every genuine triple.

At a small bin, explicitly scan the cheapest pair of its three key lists and look up the remaining key using the exact equation. At a large bin, try the median index split of each nontrivial tape as a possible next move. These trials price only containing cells. Reclip the children, reject any impossible ones, and prefer the split with least sum of the smaller pair-product bounds. Visit the chosen disjoint children. A positive terminal test reconstructs four actual quarter witnesses and its actual pivot. If every branch is exhausted, there is no acceptable physical word on the priced grade and pivot chart. Cap refusals do not certify absence.

The bin tests are sound without the choice of the scoring rule. The actual transfer cost is the paid request construction plus all attempted bin clips and terminal pair tests. It is quasipolynomial when local acquisitions and these measured quantities are. Every exact key in a terminal test comes from an acquired tape. The method lacks a uniform bound on bin work or on quarter acquisition for growing native minimum.

## Exact projection windows and full projected support

Suppose the left-half label must lie in an integer field interval \(I\). For a short left anchor \(a\), the payload key must lie in \(I-a\bmod p\), which is at most two ordinary intervals in its sorted tape. Clip to these views before forming the request. Group requests by the identical resulting payload view so that merging equal \(T\) remains sound. The same exact three-tape tests now give either an empty interval or a verified native word with a label in \(I\). When an arbitrary interval is imposed, use both pivot signs. A sign reduction on the pivot alone could move the label outside the chosen interval.

To acquire the exact projected label set on this chart, query the whole interval. When an oracle yields \(r\), retain its verified witness and recurse on the two disjoint intervals excluding \(r\). If all calls finish, no occupied key can be missed and \(M\) actual labels need at most \(2M+1\) interval queries. The quarter tapes are reused. The full-chart projection is invariant under \(r\mapsto-r\), so one can query only \([0,\lfloor p/2\rfloor]\) and reflect its nonzero hits by negating the output words. The routine reports one witness per distinct label. Physical multiplicity or a uniform state over all completions requires retaining the relevant grade and history counts separately.

## Degree-128 native checks

The [replay](../code/experiments/pivot_quarter_target_tree.py) acquires one base-quarter bank and certifies all lower positive grades from the same fixed-pivot coverage. It verifies membership and energy for each returned word. The direct control uses the same tapes, requests, root clips and exact tests, with one terminal pair scan in each root instead of further target-bin refinement.

| Native fixture | LLL cap | Certified minimum | Base quarter records | Charged tree search events | Same-tape direct control |
|---|---:|---:|---:|---:|---:|
| \(n=128,p=6394600193,\omega=2277866849\) | 5 | 5 | 3,972 | 14,339 | 18,592 |
| \(n=128,p=5233184513,\omega=3567123032\) | 8 | 7 | 79,612 | 1,729,894 | 2,932,212 |
| \(n=64,p=67073,\omega=1266\) | 5 | 4 | 964 | 550 | — |

Search events include request interval tests, short-anchor pairs, bin pretests and terminal pair tests. They do not include local preprocessing. On the second row the code visits 83,714 local sparse prefixes and transforms 79,612 mirrored local keys. Its grade-seven witness has signed sites \((15,-1),(24,1),(25,-1),(64,1),(72,1),(78,1),(83,1)\). An entire physical half catalogue through the same light cap three on 63 active positions would have 325,627 records. The search acquires no such half catalogue. The numerical savings in the last two columns compare counts of different tests, without a timing claim.

The first degree-128 fixture also verifies the exact fixed pivot half projection. It has four labels
\[
          2106383781,\quad 2281008962,\quad 4113591231,\quad 4288216412 .
\]
The two lower-half labels are acquired in five interval calls, with the others obtained by sign reflection. Total search work is 241,350 events, using the same 3,972 base quarter records. A separate original-support audit finds exactly 256 shortest words of grade five in one signed rotation orbit. Filtering those verified words by the fixed chart gives the same four labels. [Independent native shell audit](UNIMODULAR_NEIGHBOR_FOLD.md)

As interval controls, at grade five the zero singleton is certified empty after 401 search events. The interval \([1598650049,3197300096]\) returns the verified label \(2281008962\) in 1,543 events. These are tests on the fixed pivot projection. Neither computes every physical completion. Four hundred further finite tests compare the window-restricted three-tape matcher with exhaustive original quadruples under randomly generated signed phases.

~~~text
python3 -u experiments/pivot_quarter_target_tree.py --fixture 5233184513 --through --budget 6000000
python3 -u experiments/pivot_quarter_target_tree.py --fixture 5233184513 --through --budget 6000000 --plain
python3 -u experiments/pivot_quarter_target_tree.py --fixture 6394600193 --cap 5 --project
~~~
