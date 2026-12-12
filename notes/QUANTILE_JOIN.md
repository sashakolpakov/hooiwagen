# Quantum search over consecutive ranks in the native join

Let $n$ be a power of two, let $2^{n/4}\le p<2^{n/4+1}$ be prime,
and let $\omega\in\mathbb F_p$ have order $2n$. Write
\[
\sigma(x)=\sum_{j<n}\omega^j x_j,\qquad
I=\ker(\sigma:\mathbb Z^n\longrightarrow\mathbb F_p),\qquad
\mu=\min_{0\ne x\in I}\|x\|^2.
\]
There is a bounded-error quantum algorithm returning an actual shortest
vector with probability at least $1-2^{-\lambda}$, using
\[
2^{(.15320+o(1))n}\operatorname{poly}(S,\lambda)
\quad\text{gates},\qquad
2^{(.12503+o(1))n}\operatorname{poly}(S,\lambda)
\quad\text{bits and qubits}. \tag{1}
\]
Here $S$ is the input bit length. Lists, circuit construction and data
movement are included; no QRAM or unit-cost indexed memory is assumed.
Every returned vector is checked for integrality, congruence and energy.
The two-level construction uses this rank circuit for shorter intermediate lists and improves the gate exponent to .14086. [Two-level search](NESTED_INTERVAL_JOIN.md)
The possible error is missing the first feasible energy, not a false
congruence test. This remains an exponential algorithm for this native
prime family, not a quasipolynomial algorithm for general modules.

## Inputs inherited from the four-list construction

Use the cap, representations, heavy-coordinate guesses and cyclic cuts
proved in [REPRESENTATION_JOIN.md](REPRESENTATION_JOIN.md). The computable
upper bound satisfies
\[
\mu\le U\le b_0n+o(n),\qquad b_0=1717/25000.
\]
First exhaust the integer ball through $n^{2/3}$; this costs
$2^{O(n^{2/3}\log n)}$ bit work. At each subsequent integer threshold
$B\le U$, try every possible odd-coordinate count $0\le\nu\le B$
and every heavy/cut pattern. There are $2^{o(n)}$ patterns. A pattern
specifies four explicitly enumerated half-lists, two for $g$, two for
$h$, whose disjoint supports and fixed heavy vectors make
$q(g),q(h)$ additive within each side. Retain only intermediates with
\[
q(g),q(h)\le E=(B+\nu)/4+\lceil\sqrt B\rceil.
\]
Let $l\ge1$ be the greatest actual half-list length. Empty sides can be
discarded. Let $K=2^{o(n)}$ be the computable pattern-count bound in the
linked construction and set
\[
M=\max\{1,\lfloor 2^\nu/(64K)\rfloor\}.
\]
Choose a uniform affine permutation $s\mapsto As+b$ of $\mathbb F_p$,
with $A\ne0$, and an ordinary interval $J$ of size $\lfloor p/M\rfloor$.
For $M=1$, simply omit the filter. The two intermediate keys are
\[
\kappa_g=A\sigma(g)+b,\qquad
\kappa_h=-A\sigma(h)+b,\qquad \kappa_g,\kappa_h\in J. \tag{2}
\]
Equality of these keys is exactly the root congruence for $g+h$.

Two facts from the linked proof are used without strengthening them.
At $B=\mu$, one enumerated pattern and a constant fraction of its
affine trials retain a valid representation of a minimum. Also, for
$n^{2/3}<B\le\mu$, each syndrome fiber among the retained intermediate
vectors has size at most
\[
F=\widehat F_B
 =100U\,2^{\lceil200(n+1)/\lfloor\sqrt B\rfloor\rceil}
 =2^{o(n)}. \tag{3}
\]
In a fixed pattern each intermediate vector has a unique half-list
representation. Thus this also bounds record multiplicities within a
side. No distributional assumption on the syndromes is made.

## Exact interval counting

For an interval $I'\subseteq J$, count the valid intermediate records
from each side whose keys lie in $I'$. Partition a right half-list by
its integer energy and sort each part by its key contribution. There
are only $\operatorname{poly}(S)$ energy bins. For a left entry, the
energy cutoff determines the allowable bins, and the key constraint
gives at most two ordinary intervals per bin after modular wrap. Include
the heavy contribution and the affine offset exactly once.

Endpoint ranks are computed by sorting all endpoint queries with the
right entries and scanning prefix counts. Endpoint type resolves ties,
so closed intervals and repeated keys are counted exactly. The total
cost is $l\operatorname{poly}(S)$ Boolean gates, even when the interval
endpoints are in superposition: use fixed sorting networks on padded
registers, rather than a random-access binary-search oracle.

Compute the two counts $R_g,R_h$ on all of $J$, and abort the trial
if either exceeds its original per-side cap
\[
C_i=64\left\lceil\max\{1,L_{i,1}L_{i,2}/M\}\right\rceil.
\]
These count only energy-valid records. Each count is bounded above by
the original raw-pair count, so this change preserves every trial that
passed the original caps. Markov's bound from that construction still
leaves constant success probability. The combined count satisfies
\[
R=R_g+R_h=O(1+l^2/M). \tag{4}
\]
No pair list of size $R$ is materialized.

## A capped exact predicate on rank chunks

For $R>0$, partition the combined sorted multiset of intermediate
records into $N=\lceil R/l\rceil$ consecutive rank chunks, each of
length $l$ except possibly the last. Prefix counts locate the keys
at a chunk's first and last ranks by $O(\log p)$ exact binary-search
steps. Report every record from either side between those keys,
including the whole key group at each endpoint.

For $B\le\mu$, a combined key group contains at most $2F$ records.
Consequently the reported interval contains at most
\[
T=l+4F \tag{5}
\]
records. Count before reporting and reject a chunk whose count exceeds
$T$. After reporting, also reject it if any per-side key group exceeds
$F$. These tests discard no chunk through $B=\mu$. They remain
mandatory at later thresholds, where the geometric fiber bound need
not hold.

Within a passing chunk, enumerate all opposite-side pairs of equal key.
There are at most $TF$ such pairs. Compute the actual energy
$q(g+h)$, including its cross terms, and test nonzero output and
$q(g+h)\le B$. The predicate is marked precisely when one passes.
If a representation of a minimum survives, the chunk containing its
left record contains the entire right group at that key. Hence some
chunk is marked, regardless of the winning key's position or frequency.

All reporting uses fixed caps, not coherent data-dependent allocation.
Prefix sums assign the right-index ranges to output slots; sort padded
slot queries against range starts to recover their parent ranges. To
fetch payloads, sort all requests with the input table, propagate the
payload within equal-index groups, then restore slot order by another
sort. This costs $O(l+T)\operatorname{poly}(S)$ gates. Apply the same
batch procedure to the at most $TF$ root pairs. Allocate padded
registers for these caps in advance, and control their use on the
overflow flags. An overflowing branch has predicate zero.

Comparators, scans, bounded integer arithmetic and payload propagation
have reversible Boolean implementations: retain intermediate bits,
copy the answer and reverse the computation. Sorting histories and
record widths contribute polynomial factors. Thus one exact predicate,
including its uncomputation, costs
\[
O((l+F)F)\operatorname{poly}(S)
\quad\text{gates and workspace}. \tag{6}
\]
Input-table preparation and every lookup are charged in this bound.

## Quantum search and end-to-end error

Search the chunks using the bounded unknown-number search of
[Boyer, Brassard, Høyer and Tapp](https://arxiv.org/abs/quant-ph/9605034),
with a fixed $O(\sqrt{1+R/l})$ predicate-call cap. Pad the index space
to a power of two and leave extra indices unmarked. Hadamards prepare
this index space exactly. One sufficient bounded implementation is
particularly simple. If its size is $P$, choose a power of two
$\sqrt P\le m<2\sqrt P$, choose $j$ uniformly from $0,\ldots,m-1$, and
perform $j$ Grover iterations. When $0<k<P$ indices are marked, put
$\sin^2\theta=k/P$ for analysis only. The mean success probability is
\[
\frac12-\frac{\sin(4m\theta)}{4m\sin(2\theta)}
\ \ge\ \frac12-\frac{\sqrt2}{8}\ >\ \frac14.
\]
The all-marked and size-one cases are immediate. There is no success
when $k=0$, but work is still capped. Thus neither a count of the marked
chunks nor approximate angle synthesis is needed. Reevaluate a measured
chunk to extract and verify an actual witness.

There is no numerical estimator or finite-precision error in this
predicate: energies, counts, ranks and congruences are exact integers.
Reversible Boolean gates and the usual Grover reflections can be
implemented exactly with a fixed finite gate set. Uniform finite random
choices use capped rejection; choose the rejection budget so its total
failure probability per search is a small constant. An aborted draw
aborts that trial. Conditional on acceptance, affine choices retain
their exact uniform law.

At $B<\mu$ a marked chunk is impossible. At $B=\mu$, a good pattern
has constant probability of passing the affine caps, retaining a
minimum and finding its marked chunk. Run $O(\lambda+1)$ independent
trials per pattern. The chance of missing this threshold is then at
most $2^{-\lambda}$. A later output can be longer than a minimum only
if this event occurred. All counting, chunk-size and group-size caps
remain enforced after such a miss, so it cannot increase the work bound.

For one pattern and trial, (4)--(6), including half-list generation and
the initial exact count, give
\[
2^{o(n)}\operatorname{poly}(S)
\max\{l,l^{3/2}/\sqrt M\}
\quad\text{gates},\qquad
2^{o(n)}l\operatorname{poly}(S)
\quad\text{bits and qubits}. \tag{7}
\]
The threshold scan, odd-count guesses, patterns, repetitions and
small-energy stage have the costs already charged above.

## Exponents and checks

For $t=1/56$, the four-list bound reads
\[
\log_2 l\le\tfrac n2\log_2\Theta(t)
 +\tfrac{B+\nu}{8}\log_2 56+o(n),\qquad
\log_2 M\ge\nu-o(n).
\]
Both work terms in (7) increase with $\nu\le B$, since
$3\log_2 56/16-1/2>0$. Their upper bounds are largest at
$\nu=B=b_0n+o(n)$. Let
\[
A=15971224611,\quad D=15420489700,\quad
\alpha=\tfrac12\log_2(A/D)+\tfrac{b_0}{4}\log_2 56.
\]
The linked theta-series estimate gives $\Theta(1/56)\le A/D$, and
\[
\alpha=0.1250254621\ldots<.12503,\qquad
\max\{\alpha,3\alpha/2-b_0/2\}
 =0.1531981932\ldots<.15320.
\]
The strict inequalities follow from exact integer certificates
\[
A^{50000}56^{1717}<2^{12503}D^{50000},\qquad
A^{150000}56^{5151}<2^{37508}D^{150000}.
\]
Both certificates were replayed with integer arithmetic. The standalone
[exact predicate replay](../code/experiments/quantile_join.py) checks interval
counts, modular wrap, energy cutoffs, tied chunk boundaries and equality
with exhaustive pairing in 512 finite cases. Run:

    python3 experiments/quantile_join.py

This checks the finite predicate; the quantum bound follows from its
reversible circuit construction and the capped search argument, not
from a quantum simulation.

The remaining exponential factor pays for processing the half-lists on
each oracle call. No recursive compression or quasipolynomial bound is
claimed.
