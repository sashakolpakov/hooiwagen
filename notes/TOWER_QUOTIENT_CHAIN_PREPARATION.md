# Selecting tower blocks by the original integer checks

Use a canonical physical-word circuit with binary trial vector $x$, integer columns $v_i$, and acceptance equations $Vx-b\in L_0$. The lattice $L_0$ can be zero. The circuit can accept every nonzero word through the input incumbent and provide its energy on output wires. This same acceptance target is used for the whole preparation. [Canonical full-input compilation](FULL_INPUT_ROOT_READOUT.md)

Choose a list of $N$ blocks from the input, for example the subtrees of a written tower. Each block has a chosen ordering of its bit positions. All sets and lattice computations below are on the integer check rows, so conductor congruences can be carried as part of $L_0$.

## Finding integer variables for one block

For a block $B$, compute $L_B^0=L_0+\langle v_i:i\notin B\rangle_{\mathbb Z}$. Allow an edge from an earlier position $i$ to a later position $j$ of $B$ when $v_j-2v_i\in L_B^0$. This is an HNF test. Find a maximum matching between the left and right copies of the positions using these edges. Its arcs give a minimum path cover respecting the order. Every path cover gives a matching with one fewer edge than vertices on each path. Conversely every matching gives vertex-disjoint paths since the order precludes cycles. Different written orders may be included as separate tests.

For each path $c=(i_0,\ldots,i_{l-1})$ keep its initial column $a_c=v_{i_0}$ and its individual differences $v_{i_{h+1}}-2v_{i_h}$. Let $D_B$ be the integer span of all retained differences. Modulo $D_B$, the exact contribution of this path is $a_c z_c$, where $z_c=\sum_h2^h x_{i_h}\in[0,2^l-1]$. Its binary expansion recovers the actual positions. This representation is available even when none of the consecutive columns double in the original check matrix. Ignore any block whose path count exceeds the input budget $d$.

Suppose positions $F$ have already been fixed. Price the following box of candidates for the entire block, including its previously fixed positions,

\[
 b-\sum_{i\in F\setminus B}v_i x_i-\sum_c a_c z_c
   \ \in\ L_0+D_B+\langle v_i:i\notin B\cup F\rangle_{\mathbb Z}.
\]

The true block tuple satisfies this necessary condition. Compute its solution coset in the $z_c$ by integer linear algebra. Its rank is at most $d$, including when the exterior lattice has many generators. In a basis of that coset the chain boxes are linear inequalities in at most $d$ integer parameters. One fixed-dimensional integer feasibility call tests the box. Bisect in the most significant chain digits to enumerate up to $K+1$ tuples. Capped enumeration costs $2^{\mathrm{poly}(d)}(1+K)\mathrm{poly}(S)$ for input bit length $S$, since each emitted tuple has at most the original number of bits. Count the raw tuples before testing the fixed positions in $B$. On overflow this test gives no decision. Otherwise discard tuples inconsistent with those positions and restore every surviving actual bit. An empty result prunes the current branch. [Integer programming in fixed dimension](https://link.springer.com/article/10.1007/s10107-024-02084-1)

## Why an unknown useful order can be found

For nested compatible fixings $F\subset F'$, the set of raw tuples above only shrinks. Newly fixed positions outside $B$ contribute a particular vector from the old exterior lattice. Positions inside $B$ leave the raw test unchanged and add ordinary bit tests. The fixed defect lattice $D_B$ is essential for this monotonicity. The price of the same test stays within its cap under further correct fixings once it has passed.

Apply any available singleton that fixes at least one new bit, scanning the whole block list again after each change. When no singleton applies, try every block with at least one unfixed bit and two through $K$ filtered tuples from a completed raw list. Branch on its actual patterns. Stop the paid search after $k$ such choices, and check the original input on completed words.

If one global minimum can be completed by these tests with at most $k$ multiple choices in any order, this search returns a global minimum. Along the successful path any free singleton must agree with the minimum. Replay the first step in its hidden order with an unfixed position. Previous hidden assignments have already been made, so its raw test is still affordable and its filtered list still contains the true tuple. A previously ambiguous step may become forced. An ambiguous step that still needs a choice is in the scanned list. Induction bounds the consumed paid depth by $k$. Each search node charges at most $1+m$ full scans, for $m$ input positions. The total bound is

\[
    (1+NK)^{k+1}\,2^{\mathrm{poly}(d)}\,\mathrm{poly}(S,N,K).
\]

This is also an initial-state guarantee before choosing any winning block. One can retain every completed, physically verified word in the above budget, deduplicate it and prepare the equal-amplitude state over the least-energy retained words. Its energy is the true minimum under the one-path hypothesis. Alternatively, after each deterministic singleton phase, draw a uniform index from $NK$ slots for the block and tuple, with an explicit failure outcome in unused slots. A particular completed minimum then has probability at least $(NK)^{-k}$ in the labelled preparation. That construction gives a pure uniform state on *all* minima only with the appropriate coverage and deduplication. Without coverage a returned word is an upper bound.

The inputs determine the path covers, the quotients, the raw list sizes, and the energy of every emitted word. The unresolved bound is on the number of ambiguous choices along a minimizing path for an unrestricted original input. No estimate on the total number of false prime residues is required by this criterion. [Full-score doubling chains](DOUBLING_CHAIN_WINDOW_BOUND.md) · [Original-row block tests](VALUATION_WINDOW_READOUT.md)

In a growing check-matrix example, the columns in block $i$ are $2^h e_i+\mathbf1_{h>0}e_{i+1}$, omitting the last term in the final block. After the preceding blocks are decoded, the current integer is determined by row $i$. Later rows still need the actual digits because each nonleading set bit contributes one to the following row. On seven 43-bit blocks scanned in reverse order, 21 capped lists overflowed and seven became singletons. The replay recovered all 301 bits. It also compared the one-variable quotient price with exhaustive HNF membership at 243 right-hand sides. The fixture tests the local operation on original check rows. [Replay](../code/experiments/quotient_chain_source.py)

An overflowing raw list can still constrain a grade. Pin-counts on the same box recover linear equations and congruences satisfied by all its physical bit tuples. These permit repeated strict cuts on an original affine grade at a bounded total count. [Affine lattice of a whole window](TOWER_WINDOW_AFFINE_HULL.md)
