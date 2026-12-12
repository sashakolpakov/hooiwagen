# Delaying a large modulus until its local alphabets fit

For an exact named score, [local interval refinements](RAW_INTERVAL_WINDOW_TRANSFER.md) can expose a small raw transfer width without an auxiliary modulus.

Start from a written layered graph with integral additive arc readings \(a_e\). A path from a fixed start to a fixed terminal has score \(A=\sum_e a_e\). The current genuine target is \(A=t\). A known finite bank of distinct auxiliary primes gives the necessary guard \(A\equiv t\bmod M\), where \(M\) is the product of the selected primes. Neither a large \(M\) nor refusal to build one product implies refusal at a later product. A local size bound can be tested before any full product is built. [Adaptive divisor cuts](ADAPTIVE_RESIDUE_FACTOR_CREDIT.md)

## Factor domains and inexpensive propagation

For each selected prime \(q\), price forward and backward residues separately. At vertex \(v\) retain the allowed prefix residue domain \(R_q(v)\) of that factor. For a modular guard it is sound to remove any arc that fails to carry some allowed residue at its source to an allowed residue at its destination for even one factor. Recompute the unary tapes on the remaining graph, maintaining the old domains as constraints. Every combined accepting path survives these operations.

An inexpensive refinement uses integer prefix and suffix score extrema \(I_v,J_v\). Combine the singleton domains at \(v\) by CRT to obtain one prefix congruence \(x\equiv a_v\bmod m_v\). For each remaining candidate residue \(r\bmod q\), join it with this class. Retain it only if some prefix score in \(I_v\) meets the resulting congruence and some suffix score in \(J_v\) meets the complementary congruence. These are integer floor tests.

If the raw terminal score range contains only a paid number of integers \(T\equiv t\bmod M\), acquire those actual integers directly by interval division. Replace \(I_v\) by the union of \(I_v\cap(T-J_v)\) over these integers. Every surviving path still satisfies this necessary condition. If there are too many terminal integers, omit this refinement. An empty union can delete the vertex. The combined propagation terminates after at most the initial number of individual residue entries plus the number of arcs have been removed. Each sweep prices only individual small-prime tapes and arithmetic on the bit length of \(M\).

## The summed width gate

Write \(I'_v\) for the retained interval union, or \(I_v\) when the terminal integer step is skipped. At each vertex two explicit candidate lists are available.

- Enumerate the tuples of allowed per-factor residues, map each by CRT and retain only congruences compatible with the prefix and suffix intervals.
- Enumerate the integer points \(x\in I'_v\) with \(x\equiv a_v\bmod m_v\), test the other domains, and deduplicate the residues modulo \(M\).

The second route's input size is computed by floor sums before it runs. Every actual accepting prefix congruence occurs in either list. One may use the cheaper route independently at each vertex. The exact numerical preflight bound is
\[
 K=\max_i\sum_{v\in V_i}
      \min\left\{
          \prod_q |R_q(v)|,\quad
          \big|\{x\in I'_v:x\equiv a_v\bmod m_v\}\big|
      \right\}.
\]
An empty unary domain gives room zero. Test this bound with integer bit arithmetic. If it fits the budget, build only the listed states \((v,x\bmod M)\). An arc has the usual additive transition \(x\mapsto x+a_e\bmod M\). The resulting dynamic program is exact. A false candidate state cannot create a false accepted path, and every original accepting path was retained in every local test. The count is on actual paths, with no approximation to signed or positive weights.

The joint transfer costs at most the printed width times the base arc budget, up to arithmetic and mark costs. A fixed-degree additive moment packet propagates in the same graph. Thus the construction supplies exact conditional prefix weights whenever the underlying source weight has such a packet, or is a product of written local weights. Arbitrary black-box path weights require their own transfer. Repeated physical path representatives can either be retained with their measured weights or eliminated by the source's existing unranking rule.

### Virtual products skip expensive predecessors

Preflight uses the written graph and selected factors, without requiring any earlier intersection has been enforced. In particular, one can multiply in more primes symbolically, before pricing the earlier joint counts. Every genuine path satisfies the new necessary factors automatically. Scan a predetermined or otherwise paid family of products. Refuse high-width cases using only unary propagation, then try a later product. A product larger than the maximum possible nonzero \(|A-t|\) makes the final congruence exact. This amortizes a sequence when a later product has small measured width even after one or many earlier products exceeded the cap. All refused preprocessing is included. No assertion is made that the width must eventually become small.

## Pair-functional compression of simultaneous active factors

If the unary gate is too large, price two-factor modular tapes on the same current graph and target. For each vertex and pair \(q_i,q_j\) this gives an allowed table \(T_{ij}(v)\) of actual locally consistent joint prefix residues. It costs a numerical modulus at most \(q_iq_j\) and can use the old unary domains as a starting filter. A table containing a single value of residue \(j\) for each attained residue \(i\) gives a partial function \(i\to j\). The table need not be a full Cartesian product.

At each vertex form the directed dependency graph of these functions. Select one seed from each source strongly connected component, choosing a smallest unary alphabet inside that component. Every factor is reachable from one of the seeds. Enumerate the seed values alone and propagate the functions. Reject conflicting propagation, missing images, pair-table violations and failed interval tests. A path's complete valid tuple is determined by its seed values, so the product of only the seed domain sizes is a third upper bound on the enumerations needed at that vertex. An empty pair table deletes the vertex. Take the minimum with the two previous bounds and sum them at each layer as above.

More generally a paid small-factor table can supply a functional dependency from several seed values at once. An acquired seed list whose closure contains the factors suffices. Naively trying all lists through a polylogarithmic size gives a quasipolynomial acquisition bound at polylogarithmic table arity. Neither a guessed correct residue nor a guessed physical word is involved.

Pair tables cover the graph, target and source domains on which they were computed. They remain valid upper constraints on subsequent restrictions of that same graph. Enlarging the source or changing the target needs a new justification or new prices. The pair budget is charged as a fallback on the failed unary gate. It does not require paying a full product just to learn the functions.

## Replays and a width obstruction

At the actual degree-16 native overflow \(p=47809,\omega=21588,B=8\), with first-pass cap 500, use primes \(2,3,5,7,11,13,17\) in that order. The independently audited full series is

| Virtual modulus | Summed width bound | Actual accepted paths |
|---:|---:|---:|
| 2 | 926 | 78,560 |
| 6 | 2,004 | 26,042 |
| 30 | 5,672 | 5,308 |
| 210 | 14,687 | 700 |
| 2,310 | 16,770 | 32 |
| 30,030 | 20 | 32 |
| 510,510 | 20 | 32 |

Use the skip replay with joint-width budget 100. No prefix product through 2,310 reaches the joint transfer. The virtual product 30,030 admits it in width 20, after which the raw height bound and independent original-prime enumeration prove all 32 shortest words were counted. This fixture treats each of five terminal charts separately. Across all tested products, including the final product's repeated preprocessing, it pays 12,387,548 unary transitions, 2,020,133 CRT domain tests and 394 joint transitions. Exact lower grades are checked by the independent original audit. The raw ranges are small enough for alternative finite methods. The point of this replay is to verify an intermediate-width skip without using any answers from the refused products.

At \(p=1153,\omega=194,B=4\) the same bank gives accepted-path counts \(5462,1874,372,64,32,32,32\) and final joint width 28. Two earlier controls at \(p=337\) and \(p=641\) counted 16 and 96 true paths with final widths 12 and 52.

A separated example uses \(m=20\) odd factors \(q_j\). Put \(a_j=M/q_j\), and let the two sign choices of block \(j\) contribute \(a_j(s_j-t_j)\). The exact modular guard forces \(s_j=t_j\) independently. The 126-bit modulus has \(2^{20}\) accepting paths. In block order the maximal local width is two. In the order with all \(s_j\) before all \(t_j\), the midpoint has \(2^{20}\) distinct genuinely live prefix residues, one for each sign vector. Unary and pair prefix conditions leave the independent signs. The estimator detects and refuses that order. This obstruction applies to explicit residue enumeration in the given order.

A different example puts two independent signed readings of size \(M+1\) on a two-step path. Each of twenty simultaneous factors sees the same sign up to its local residue identification. The unary bound is \(2^{20}\) and the raw interval bound remains large. Every two-factor table identifies the sign. The pair-functional route gives two keys and counts the two actual accepting paths. These synthetic examples isolate the effect of local activity and of correlation. They make no first-shell native claim.

The native count fixture uses exact additive arc increments after dividing the rounded mismatch. With scale \(Q\), increment \(w_i f_i-p(t_i+z_i-t_{i+1})/Q\) is integral and its sum differs from the wanted target by the divided raw mismatch. Thus computing an auxiliary factor never requires a numerical \(Q\)-counter. [Replay](../code/experiments/active_modulus_local_alphabets.py)
