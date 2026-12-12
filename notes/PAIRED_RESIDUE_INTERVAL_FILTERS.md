# Pricing paired residue overflow with short terminal blocks

A layered digit graph emits a paired trial \(x,y\) and difference \(f=x-y\). The rounding-cube graph permits \(x_i\) at the two adjacent integers to the guide midpoint. It charges caps on \(q(x),q(y)\), the exact \(q(f)\), and asks for the exact count and one-bit marks after \(\sigma(f)=0\) at the input split prime. Building both complete residue halves can overflow before their compatible merge. The two operations here give certified alternatives with an explicit total-work price. [Original paired bucket transfer](MIDPOINT_ROUNDING_CONCENTRATION.md#signed-readings-on-the-entire-rounding-cube)

## Charge a small unexpanded terminal block

Split the digit sites into two ordinary prefix tables and a short set of still unexpanded sites. The short set can include sites from both arms. Price its own exact catalogue using the actual prime arithmetic. If it has \(s\) sites with at most \(D\) local paired choices, it costs at most \(D^{O(s)}\) updates and stores only its occupied keys. Split all three tables by the three energy grades \(v=(q(x),q(y),q(f))\). Within each grade bucket the dictionary maps a native partial key to the count and marked counts. Independent per-site choices, as in the rounding cube, give this product directly. A digit graph with additional dependencies needs compatible boundary states retained as part of each bucket.

For a catalogue grade \(u\) and two compatible ordinary grades \(v,w\), let \(S_u,L_v,R_w\) be their three occupied dictionaries. For each \(h\in S_u\), iterate the smaller of \(L_v,R_w\) and query the complementary original residue \(-h-r\bmod p\) in the larger. Both inequalities and the exact difference-energy grade depend only on \(u,v,w\), so this accepts precisely the required original pairs. Given their unmarked counts \(N_S,N_L,N_R\), a mark from the left contributes its marked count times \(N_SN_R\). The other two sites of origin use the corresponding products. Each digit belongs to one block, so no inclusion correction is needed.

Before probing, grade sizes and the short catalogue give the exact number of residue probes
\[
                   J=\sum_{u,v,w\ {\rm compatible}}
                         |S_u|\min(|L_v|,|R_w|).
\]
Pay the catalogue, the two partial tables, their grade indexes, and the enumeration of compatible grade triples. Charge \(J\) probes including misses and the marked arithmetic on hits. A cap can reject an expensive join before probing. At a completed pair of prefixes, the next ordinary arc-scan cost is also known from the current bucket sizes and local alphabets. Thus a preflight branch can choose the budget-compatible method using these measured costs, while charging both the planning and every aborted expansion. In a fixed capped schedule one can stop at the first very wide layer of either arm, keep the previously built partial table unchanged, and put the still unexpanded digits of both arms in the catalogue if the resulting \(s\) is affordable. An attempt beyond the last complete prefix may be abandoned before it accumulates more than the requested width and is counted. This procedure prices the actual source, including all unhelpful guides and missing buckets. It uses no \(p\)-entry array.

A one-sided special case streams the final right emissions against a paid left dictionary indexed by key and exact difference grade. Reject absent compatible left keys before allocating a right terminal or updating its payload. Cache exact compatible left grade sums at the right emission's grade and key, so repeated payload contributions need no repeated scan. Joining both short remainders at once lets neither terminal table materialize. The measured \(J\) decides when the shorter-table route also saves total work, rather than only peak width.

## Read the opposite word from a singleton count

Let \(R=\lfloor\sqrt{\operatorname{cap}(y)}\rfloor\) and \(D=2R+1\). Add one payload lane accumulating the sum of the packed readings
\[
                  E(y)=\sum_{i=0}^{n-1}(y_i+R)D^i .
\]
This is an additive digit mark, so each local edge adds its own summand times the incoming unmarked count. Joining independent blocks multiplies the additive lane from each block by the unmarked counts in the others. Use lane width greater than \(\log_2(\#\text{possible pairs})+n\log_2 D\), preventing overflow into another lane. For a singleton full bucket this lane directly gives \(y\), by ordinary base-\(D\) division. The original rounding marks give \(x\). This completes the physical readout without a named opposite-fiber call.

If a bucket is known to have count at most \(K\), use a joint packed code for \(x,y\) and keep its power sums through \(K\). The code is additive across sites, so the binomial identity computes these lanes at each merge in \(O(K^2)\) arithmetic operations on polynomial-length values for polylogarithmic \(K\). Newton identities and exact univariate factorization recover the multiset of actual codes. This extra price applies even when the witnesses have different anchors.

## Use raw carry intervals before inserting an exact key

Fix \(t\ne0\bmod p\) and write \(w_i=\operatorname{ctr}_p(t\omega^i)\). A complete record with target key \(g\) has a raw score \(S=\operatorname{ctr}_p(tg)+hp\). Through difference cap \(B\), its magnitude is at most \(\max|w_i|\min(B,\lfloor\sqrt{nB}\rfloor)\), leaving \(O(1+B)\) values of \(h\). Pick an affordable auxiliary modulus \(A\) coprime to \(p\), allowing \(A=1\). Augment the ordinary energy graph by the partial raw score modulo \(A\). Optionally add its partial readings against \(k\) independent short native move rows. At an exact first-shell grade, every global minimum \(f\) distinct from a written move \(u\) has \(2\langle u,f\rangle\le q(u)\). At a native grade \(e\) with certified lower bound \(\mu_0\), use \(2\langle u,f\rangle\le e+q(u)-\mu_0\) for exact pruning. Handle the known words \(f=u\) by fixing the difference digits and doing the ordinary mark transfer. Make their counts disjoint from the filtered run by excluding these strings with a small digit trie. Without a lower bound, the stricter move test is a first-shell preserving filter. On a nonzero named child key, use the raw test alone unless valid additive constraints were inherited. [Compiling the short native moves](WHOLE_ANCHOR_QUOTIENT_TRANSFER.md)

Forward min-plus and max-plus compute the exact raw prefix score extrema \(F_-,F_+\) at each augmented vertex. Keep terminals satisfying the ordinary energy and optional move tests and where at least one permitted total \(S\) lies in their extremal interval and has the terminal auxiliary residue. Compute the suffix raw extrema \(T_-,T_+\) backwards from those terminals. Every valid record crossing the vertex with total \(S\) has its raw prefix score in
\[
             [F_-,F_+]\cap[S-T_+,S-T_-]\cap(a+A\mathbb Z).
\]
This safety remains valid when extrema fill holes in the attainable set. For any nonempty interval written \(a+A[\ell,u]_{\mathbb Z}\), its allowed original key \(r\) in the common coordinate \(tA^{-1}r\bmod p\) occupies exactly the cyclic interval \(A^{-1}a+[\ell,u]\bmod p\). Take the union at each ordinary energy vertex over all augmented states and allowed totals. Store its disjoint intervals. Both halves can be compiled independently by reversing site order.

Use this union as a necessary test before inserting a candidate exact state. The exact residue transfer adds no move or auxiliary reading to its state, and dropping a rejected state preserves every genuine full pair that satisfies the guards. Price both extremal passes, all interval construction, every rejected lookup, and the exact table work. If all move rows have squared norm at most \(4B\), each partial reading lies in \([-2B,2B]\). The augmented width is at most \(A(4B+1)^k\) times the ordinary coarse width. The number of intervals before merging is at most the augmented width times the number of carries. Several banks can supply separate necessary tests without multiplying the exact table state spaces. Their preprocessing and lookups still have to pay for themselves.

The same intervals can name a short join when both exact residue tables are expensive. Fix compatible energy tuples and choose one interval from each bank for both sides. Since the right key is \(g-r\), every chosen interval imposes \(L_j\le u_j r+c_j-p z_j\le U_j\) with integer wrap \(z_j\), \(0\le r<p\). Fixed-dimensional integer programming finds the least \(r\) above the previously emitted value. Taking the least feasible solution over interval choices lists distinct candidate keys, independently of the number of wrap witnesses. Charge all interval tuples and cap the output. Recursing on these named subproblems with exact child grades preserves every true pair and verifies the false-positive key proposals. At a conductor lane of degree \(m\) with \(9B\le p^{2/m}\), a named difference key has at most one bounded physical lift. Theorem B(a) prices it, and knowing \(f_i\) leaves only the original small paired grade-and-mark transfer with \(y_i=x_i-f_i\). No unconditional bound on the number of proposed keys is established here. [Named lower-conductor decoding](SPLIT_PRIME_DESCENT.md)

## Exact replay and total work

Take \(n=16,p=4166689,\omega=3129791\). Input LLL gives incumbent energy fifteen. The original guide order tests four guides at difference grade fourteen and anchor and companion caps seven before obtaining its first occupied bucket. Apply the same one-site deferral on both halves on every guide. The table compares against an ordinary exact transfer already improved by the same full global-energy liveness check.

| Guide | Complete left/right states | Deferred left/right states | Spill keys | Complement probes | Accepted pairs |
|---:|---:|---:|---:|---:|---:|
| 1 | 59,416 / 90,819 | 25,778 / 25,778 | 42 | 106,660 | 0 |
| 2 | 97,359 / 97,359 | 42,001 / 27,062 | 42 | 147,537 | 0 |
| 3 | 62,638 / 141,959 | 27,062 / 42,001 | 42 | 147,537 | 0 |
| 4 | 81,631 / 63,719 | 23,631 / 17,834 | 80 | 109,085 | 1 |

Over all four attempts, complete-transfer arc tests total 2,603,150. The deferred route pays 765,885 ordinary arc tests, 275 catalogue arc tests, 70,702 inner grade-plan tests, and 510,819 complement probes. The materialized grade indexes have 231,147 ordinary entries and 206 catalogue entries in total. Every probe is charged, including the 510,818 misses. Both routes also pay the shared coarse-liveness arc bound of 228,092. One run with the positional lane took about 2.27 seconds for the complete route and 0.98 seconds for the deferred route, excluding shared input reduction. The replay prints per-guide payload counts and timing.

The eight original readings agree. The new positional lane returns the complete physical pair in the fourth bucket without any named query. Direct original evaluation verifies the recovered difference \((0,-2,1,-1,1,-1,-2,0,0,1,0,0,0,-1,0,0)\), including its true energy and both caps.

The optional diagnostic also exercises the raw interval filters on the first occupied guide. The auxiliary-modulus-31 bank with one guide move reduces both exact terminal tables before the final join, but its much larger preparation makes it slower here. The successful full-schedule route pays no interval banks. This comparison distinguishes lowering exact residue width from lowering total preparation work. No worst-case small spill or favorable work bound is established. [Exact replay](../code/experiments/native_bucket_spill_filter.py)
