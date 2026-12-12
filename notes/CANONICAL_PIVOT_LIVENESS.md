# Acquire only viable light labels at a canonical pivot

For a physical word of exact energy \(B\), read its occupied coordinates from left to right. Each contributes a positive integer square. A canonical half crossing removes the need to build new light catalogues for every possible pivot. Attained arithmetic hulls can further reject an entire positional and energy cell before any original-prime label in that cell is acquired. [Pivot completion](PIVOT_COMPLETED_NATIVE_JOIN.md) · [Target-dependent arithmetic joins](TARGET_ARITHMETIC_JOIN_TREES.md)

## Split at the crossing before pricing keys

For even \(B=2h\), either the cumulative energy equals \(h\) between two occupied sites or some one site jumps from strictly below \(h\) to strictly above it. In the first case write \(f=u+v\) with both energies exactly \(h\) and \(\max\operatorname{supp}u<\min\operatorname{supp}v\). The parse is unique on the occupied sites. In the second case write \(f=u+cX^j+v\), where the two sides have energies at most \(h-1\), and \(\operatorname{supp}u<j<\operatorname{supp}v\). Necessarily \(|c|\ge2\). There is no zero-pivot case. For odd \(B=2h+1\), every word has one crossing digit, with both sides at most \(h\). In either jump branch the parameter \(B,q(u),q(v),c\) determines the chosen crossing without an extra test. A word cannot have two such parses.

A more general radius tradeoff reserves a whole middle group. Set \(H=\lfloor B/2\rfloor-r\ge0\) and \(2H<B\). Take the maximal prefix and suffix of the occupied coordinates whose energies are at most \(H\). They do not overlap. If the first and last remaining digit are distinct, adjoining either one to its own side would reach energy at least \(H+1\). The energy of the remaining interior, excluding these two digits, is at most \(B-2(H+1)\). Hence the middle contains at most \(2r+(B\bmod2)\) occupied sites. A single remaining digit is also possible. For a fixed middle size at least two, assign a fixed number of its earlier digits to the left and the rest to the right. The two augmented record families have exact energy types and native scores. Joining them needs only the correct complementary energy and score and the strict order of the two new boundaries. The powers of \(n\) in acquiring several augmented digits and all attempted branch types still count. The finite replay uses the simple two-branch half crossing above.

## Test endpoint cells before emitting a label

Use the ordinary centered native row with integer score \(A(x)\) and native modulus \(p\). Choose a numerical auxiliary modulus \(q\). Run a directional DP on (energy, raw score modulo \(q\)) through energy below \(h\). For even \(B=2h\), every nonzero transition that reaches energy \(h\) supplies the actual hull and number of paths at this cell's terminal coordinate \(j\). These are the records whose last nonzero coordinate is \(j\). Reverse the order for first nonzero coordinates. Each record occurs once in a direction. The DP keeps minima, maxima and difference gcds, with no exact native key register.

For a left cell ending at \(j\), aggregate the right arithmetic hulls at starts \(k>j\), separately by auxiliary residues. The right side performs the symmetric prefix aggregation. The score of any compatible half is in one of these actual marginal hulls. If none can have sum zero modulo \(p\) with the left hull, reject the whole left cell. The modular meet is a fixed-dimensional Euclidean floor-sum count on two finite arithmetic progressions, at the bit cost of \(p\). Its result need not imply an actual compatible word. It only certifies the exclusion when the count is zero. [Arithmetic-progression modular census](NATIVE_AP_EDGE_SEPARATORS.md)

Instead of merging the whole cumulative range, one can use a segment tree of boundary indices. Split the queried range into paid disjoint dyadic intervals and keep a separate residue hull on each interval. This can avoid combining unrelated boundary islands. The finite control below pays these additional tests even where they make no cut.

Pull the surviving cells back into the small auxiliary DP as allowed last-nonzero arcs. Backward reachability trims every path having no allowed stopping arc. Starting at zero, emit exact native-score labels only along the trimmed paths. The initial marginal counts give the exact number of physical half records that this coarse edge screen will emit. The number is available before the native labels. Each emitted half costs at most a linear number of physical traversal steps after the gate.

The final join groups actual left records at key \(s\) with actual right records at key \(-s\bmod p\). Sort the latter by their first occupied index. Binary search gives the count strictly after each left boundary. A count and a cumulative rank table suffice even when there are many pairs. This exact shared-key join recovers all native half crossings. It keeps no \(p\)-entry table and never tests a separate Cartesian list for every pivot. If only one word is needed, it suffices to keep the smallest left boundary and largest right boundary with a witness at each matched label.

## Use one endpoint threshold for the entire jump catalogue

Price each candidate jump \((j,c,e_L,e_R)\), with \(e_L+e_R+c^2=B\) and the two light caps above. Lower-energy prefix and suffix hulls from the same directional pass already supply every actual auxiliary cell before and after \(j\). Test each cell pair for the required native phase \(-c\omega^j\bmod p\) by a progression meet. Discard a jump specification if every pair fails.

A surviving left coarse cell \((e,r)\) can contribute a light word whenever that word ends strictly before at least one eligible pivot for that cell. The union of those endpoint conditions is just the one inequality
\[
                         \max\operatorname{supp}u < J_L(e,r),
\]
where \(J_L(e,r)\) is the largest eligible pivot. The right inequality uses the smallest eligible pivot. It is enough to store one scalar threshold per grade and auxiliary residue, even when many different pivot specifications add to it. Exact completion still uses the particular pivot and each side's true boundary.

Compile these inequalities as stopping decisions on nonzero arcs at any permitted light grade. Include the empty word exactly once if its cell is eligible. A backward path count prices the whole admitted jump catalogue before emitting it. A continuation counts positive later endpoints only, so trailing zeros cannot duplicate a light word. This acquires a single admitted light catalogue per direction for all jumps. Sort its entries by exact energy, native key and endpoint. For each surviving jump specification match the necessary native key with a range count on the two endpoints. The original digit and the two exact side grades verify all outputs.

The coarse endpoint screen is a preserving enlargement of the truly useful labels. It may keep many foreign cells, but it never removes a genuine word. For the half-crossing branch the independent initial hulls cost \(O(n(B+1)qA)\), where \(A\) bounds the alphabet size. Cumulative envelope storage is polynomial in the same quantities. The jump preflight has at most \(O(nA(B+1)q^2)\) cell-pair tests. The bit length of its floor sums is polynomial. Label acquisition and sorting are charged on the surviving physical records. A small output bound obtained from the exact gate counts supplies a conditional quasipolynomial price. There is no uniform bound on those postgate counts asserted here.

## Exact native measurements

The [replay](../code/experiments/canonical_pivot_liveness.py) prices each grade from one up to the input LLL cap. For the three inputs below it exhausts all lower grades, then recovers the whole shortest shell. Every word and the lower-grade result are independently checked against the original prime. The columns count directed physical records that would be emitted with and without the endpoint preflight. They are not a numerical prime table.

| Native input | Minimum | Exact words | Between-crossing records before → after | Jump records before → after |
|---|---:|---:|---:|---:|
| \(n=64,p=67073,\omega=1266\) | 4 | 128 | \(16,128\to14,138\) | \(2\to0\) |
| \(n=16,p=47809,\omega=21588\) | 8 | 32 | \(58,304\to29,492\) | \(9,984\to5,518\) |
| \(n=8,p=337,\omega=191\) | 6 | 16 | \(896\to62\) | \(258\to72\) |

All true words in the first two trials use the between branch. Every true word in the third uses the jump branch, although the between preflight preserves 62 foreign half records. This verifies both branches on genuine native minima.

On the degree-64 first shell with \(q=17\), the two side passes use 5,994 hull moves, 11,690 between-branch progression meets, 128 jump meets, 5,994 backward liveness tests and 21,566 emitted path arc steps. The exact join pays 6,696 key lookups and 6,224 ordered boundary queries. The lower grades pay another 6,762 hull moves, 29,512 total progression meets and 14,384 jump-key trials, along with their stated path discovery counters. Earlier per-pivot catalogues on this input acquired 341,504 physical records across both sides and all pivots. The crossing grammar has already removed most of those repeated acquisitions before the extra progression pruning. This comparison concerns record counts and exact coverage. The operations in the two preparations have different costs.

On the degree-16 first shell, the jump gate reduces exact key trials from 17,408 with the ungated shared light catalogue to 7,832, at the cost of 11,738 progression meets and 2,689 jump liveness tests. Increasing \(q\) to 97 at the degree-64 grade-four trial further reduces half records to 11,426 but raises the between preflight to 318,032 meets. Splitting the boundary range into blocks of size one or four at \(q=17\) gives no further cut there. These controls show why the preflight itself should be charged.

Run the principal larger control with

~~~text
python3 -u experiments/canonical_pivot_liveness.py --fixture 67073 --through-incumbent
~~~

The analogous commands use fixture 47809 or 337. The exact crossing and gate were additionally checked against exhaustive raw words on 220 randomized finite signed-coefficient instances across odd and even grades.
