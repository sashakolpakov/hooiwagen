# Uniform preparation at an exact energy cap with interface constraints

Consider a binary tree with \(D\) leaves. A leaf chooses a physical value, its energy and its interface key. At each parent, the two child keys determine compatibility, the parent key, and optionally a constant added to their two energies. Assume finite supports, a unique tree record per physical assignment, and a priced way to generate all participating keys and compatible pairs. A nonzero-word requirement can be carried as a Boolean key from the leaves. The root can select its required congruences and this Boolean before preparing a state.

For any cap \(B\), the construction below prepares a known-size superset of the **already compatible** physical assignments. Conditional on this superset being nonempty, the exact energy test accepts with probability greater than \(e^{-1/2}\). The bound is independent of the energy magnitudes and the density of compatible words among the unconstrained leaf choices.

## Cumulative rounding at one key

Fix \(T\ge4D\), for example \(T=4D\). At a given key, sort the distinct input energies with their positive integer masses. Start a run at its first energy, with cumulative mass \(S\) through that energy. Extend the run while the cumulative mass through its last energy is at most \((1+1/T)S\). Move every assignment in the run to the first energy, recording how to recover it. Repeat for the unprocessed energies.

Write \(F(E)\) and \(\widehat F(E)\) for the cumulative counts before and after this operation. Every moved assignment receives a lower bound on its former energy. At a threshold within a run, \(F(E)\ge S\), while the final mass included by rounding is at most \((1+1/T)S\). At a threshold between runs the two counts agree. Hence

\[
 F(E)\le\widehat F(E)\le(1+1/T)F(E).
\]

The cumulative mass at the start of the next run is strictly greater than \((1+1/T)S\). A key with \(N\) assignments retains \(O(1+T\log(1+N))\) runs. Empty keys require no runs.

First trim the leaf histograms. At every internal node combine the retained bins of compatible child keys, using the sum of their rounded energies and any key-dependent shift. Multiply their masses. Sum records with the same key and energy, then trim separately within each parent key. All assigned energies are deterministic lower bounds on the corresponding physical energies.

## Error through a join

Suppose the approximate CDF of each child lies between the true CDF and a factor \(c_L\) or \(c_R\) times the true CDF. For a single compatible pair with key-dependent shift \(s\), integrate the left CDF against the approximate right atoms. Its upper bound is

\[
 \sum_z \widehat n_R(z)\widehat F_L(E-s-z)
 \le c_L\sum_u n_L(u)\widehat F_R(E-s-u)
 \le c_Lc_R F_{L+R+s}(E).
\]

The middle expression follows by expanding the true left CDF and interchanging the sums. The lower bound follows in the same way. Nonnegative summation preserves both inequalities across all pairs leading to the same parent key. A node with \(m\) leaves therefore has inflation at most \((1+1/T)^{2m-1}\), including its own trim.

Write \(H(B)\) for the root's rounded count and \(C(B)\) for its true count after all requested interface tests. Then

\[
 C(B)\le H(B)\le (1+1/T)^{2D-1}C(B)<e^{1/2}C(B)
 \quad\text{if } C(B)>0.
\]

In particular \(H(B)=0\) if and only if \(C(B)=0\). This statement also works for a rare sublevel in a single prescribed joint residue. If local shifts are negative, retaining the full finite energy range is safe. Discarding high-energy subtrees then needs a valid lower bound on their eventual complementary energy.

Each trim preserves the first \(T\) **energy order statistics**, including ties. A run starting at cumulative count less than \(T\) cannot acquire one more record. A run starting at or beyond \(T\) cannot change the first \(T\) values. Truncating each input multiset to its first \(T\) values suffices for the first \(T\) energies of a sum-convolution or union, since an entry of rank greater than \(T\) has \(T\) predecessors even with the other summand fixed. This gives the same order-statistic statement for the whole tree. For any true root sublevel of size strictly less than \(T\), its rounded count and its physical support are both exact, before the final energy test. The strict inequality matters at a tie.

## Obtaining the physical state

In every retained bin store the consecutive blocks from the untrimmed join. A block for child bins of masses \(m_L,m_R\) has size \(m_L m_R\). Given an index, cumulative block sizes select its block. Division by \(m_R\) and the remainder give its two child indices. A physical assignment identifies its leaf choices, their bins and their offsets. The reverse traversal recovers the unique root index, so the index register can be erased. At a positive root count prepare a uniform index below \(H(B)\), unrank, and compute the original exact energy. The success branch is uniform on all true compatible assignments. Counts are integers of at most the bit length of the product of the leaf alphabet sizes plus one.

A useful bound on the work is the total cost of generating the interface keys and testing compatibility, plus sorting and storing the **pretrim** products of retained child bins. For a compatible pair with \(b_L,b_R\) retained bins this direct construction charges \(b_L b_R\) products. A small retained energy width does not bound the number of different interface keys. When a quasipolynomial tree search or a supplied tree bounds the total join price by a quasipolynomial, the resulting exact-cap state has the same preparation bound, up to bit arithmetic and gate synthesis.

For a large one-dimensional integer alphabet at a fixed modular key, the linear congruences give either an empty set or one arithmetic progression, possibly clipped to an interval. Under a positive quadratic energy, the exact CDF at any threshold is an interval count by integer square root. From a run starting at cumulative mass \(S\), ask for the energy of the record at rank \(\lfloor(1+1/T)S\rfloor+1\), using ranks starting at one. If it exists, it is the first energy of the next run. The exact CDF there includes its whole tie. A run of energies corresponds to at most two index intervals on the progression. This constructs the leaf bins and their inverses without scanning every digit. [Large-coordinate physical preparation](HIGH_HEIGHT_PHYSICAL_PREPARATION.md)

## A fixed-dimensional bag in a common lattice basis

A small bag can supply these local CDFs up to controlled outer approximation. Assume its fixed key leaves one affine lattice in a positive rational ellipsoid. Subtract the energy of the center's perpendicular component in the lattice span. In the induced Euclidean metric, the sublevel is now a translated radius-\(R\) ball in a rank-\(d\) lattice. Use the same size-reduced, \(\delta=3/4\) LLL basis at all thresholds for this key. Fix \(0<\eta<1\).

When the last Gram–Schmidt length exceeds \(\eta R/(16d^2 2^d)\), slice on its possible integer coefficient. There are at most \(1+32d^2 2^d/\eta\) choices. Recurse with the smaller residual radius, translated center and unchanged basis prefix. At zero radius, check the center directly. A zero-dimensional slice is one point to check, and a negative residual energy has no points.

Otherwise all basis lengths are at most \(\eta R/(16d^2)\). Indeed the squared Gram–Schmidt lengths can increase by at most a factor two per step going backward, and size reduction bounds each basis norm by \(2^{d/2}\) times its own Gram–Schmidt length. A centered fundamental parallelepiped has covering radius bound \(\rho=\tfrac12\sum_i\|b_i\|\le\eta R/(32d)\).

In integer basis coordinates tile by boxes with side counts \(\max(1,\lfloor\eta R/(16d^2\|b_i\|)\rfloor)\). Each box's integer points have physical diameter at most \(\eta R/(16d)\). Retain boxes whose endpoint midpoint is within \((1+\eta/(16d))R\) of the target center. They contain every true point, and all retained points are in the ball of radius \((1+\eta/(8d))R\). Translation does not affect the volume comparison

\[
 \frac{N_{\rm outer}}{N_{\rm true}}
 \le
 \left(\frac{(1+\eta/(8d))R+\rho}{R-\rho}\right)^d
 \le 1+\eta .
\]

For the first inequality, tiles centered at true lattice points cover the radius-\(R-\rho\) ball. Tiles centered at outer points are contained in the enlarged radius plus \(\rho\). The bound also ensures a dense slice contains true points. Sparse slices that are empty are recognized by recursion.

Only \((2^{O(d)}d^2/\eta)^{O(d)}\) boxes and slices are needed. In the dense case, axis \(i\)'s index range in a radius-\(O(R)\) ball has length at most \(O(1+R\|b_i^\vee\|)\). Size reduction bounds the inverse triangular Gram–Schmidt coefficients by \(2^{O(d)}\), giving \(\|b_i\|\|b_i^\vee\|\le2^{O(d)}\). Dividing by the box side count gives the claimed bound on each axis. Sparse recursion has at most \(d\) levels and fixes a coordinate at each one. All returned boxes are axis aligned in the original integer coordinates. Comparisons of the radii and the required integer divisions can be performed with squared rational quantities.

### Nesting independently computed outer boxes

The outer count \(N^+(E)\) lies between \(N(E)\) and \((1+\eta)N(E)\), but may decrease when a new tiling is used. The outer sets themselves need not nest. The following construction accounts for both effects. Scale energies to integers, fix a finite top energy, and choose \(0<\alpha<1\) with \(\eta<\alpha\). For each geometric threshold \(t_j=(1+\alpha)^j\), starting at \(1\), bisect between a low energy with \(N^+<t_j\) and a high energy with \(N^+\ge t_j\). Maintaining opposite endpoints suffices even for a nonmonotone test. At adjacent endpoints \(E_j-1,E_j\),

\[
 N(E_j-1)<t_j,\qquad N(E_j)\ge t_j/(1+\eta).
\]

These imply \(E_{j+1}\ge E_j\). Stop at the first \(t_j>N^+(\text{top})\), with a sentinel \(E_j=\text{top}+1\); a zero top count is empty. For two consecutive distinct energies \(E<E_j\), with \(j\) the first index of the larger energy, include the whole outer set at \(E_j-1\) starting at label \(E\). Take the union with all earlier sets and assign only newly introduced points to that label. The true sublevel at each intermediate threshold \(E\le B<E_j\) is included and has size at least \(t_{j-1}/(1+\eta)\).

The new outer count is less than \(t_j\). The accumulated excess from earlier unions is at most \(\eta\sum_{i<j}t_i\), since every earlier true set is contained in the current true sublevel at \(E_j-1\), and hence already in its outer set. Thus the inflation factor at \(B\) is at most \((1+\alpha)(1+\eta)(1+\eta/\alpha)\). Taking \(\alpha=1/(8T)\) and \(\eta=\alpha^2/4\) makes the factor less than \(1+1/T\). Using the same \(\eta\) as the desired final error without accounting for these unions can lose a factor of order \(1/\alpha\) in the excess. A common endpoint grid disjoints all successive boxes, including degenerate sparse slices, in time \((1+\#\text{boxes})^{O(d)}\) and supports integer counts and reversible indices. This bag replacement also preserves the first \(T\) energy order statistics. Whenever the true CDF is less than \(T\), its local multiplicative upper bound is strictly smaller than the next integer. The volume estimate applies to a full affine lattice inside the ellipsoid. Additional cuts through the ball require their own counting bound.

## Executable checks

Run `python3 experiments/glued_energy_quantiles.py`. The replay uses the direct exact-histogram trim, includes all key-pair tests, and computes the energy of every audited physical output independently of its rounded label. It checks every distinct CDF threshold against an independent histogram, including the exact equality at cumulative counts below \(4D\). The fixed-dimensional outer-box construction above is a separate proof. [Portable replay](../code/experiments/glued_energy_quantiles.py)

* Eight sites have digits \(-2,\ldots,2\), weights \(2^{85}+5^i\), the native row \((p,\omega)=(17,3)\), a mod-3 check on sites \(0,3,6\), and a mod-5 check on sites \(1,2,5\). An exact subset dynamic program tried 3,025 bipartitions to minimize the maximum product of crossing row moduli. Among peak-optimal trees it minimized the sum of child-product bounds. The selected tree kept at most 25 actual keys and expanded 5,552 bin pairs. Of 390,625 raw words, 1,500 nonzero words pass the checks. Both minimum words appeared at the first rounded energy. At \(B=17\cdot2^{85}+10000\), 904 of 918 rounded records passed and all 918 indices inverted. The worst exact-to-rounded CDF ratio over all thresholds was \(94/99\). The minimum is below \(9\min_i g_i\), so digits outside the written box cannot improve it.
* Forty-eight sites with digits \(-7,\ldots,6\) have weight \(2^{104}+57\). Neighbor differences along a permuted input path vanish modulo seven. The map onto \((\mathbb Z/7)^{47}\) is surjective, since any prescribed edge differences can be realized starting at one endpoint. Traversing the input adjacency graph gave a tree with at most eight actual keys. Its 11,886 bin-pair expansions accounted for all \(7\cdot2^{48}-1\) nonzero compatible words. Seven independent binomial laws verified the entire root CDF. Both minima were present with no false records at their energy. At \(B=12\cdot48(2^{104}+57)\), 123,039,496,592,764 of 123,099,317,078,552 records passed. Endpoint indices and 250 seeded random bulk indices inverted.
