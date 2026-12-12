# Exact geometry of the ramified-layer repair

On the previously missed degree-32 nonprincipal seed-two metric, the third layer gives a word of squared energy 100. The fourth layer gives another optimal column. The original Gram and action determine both computations. The choice of this rule followed inspection of the original failure, so these ten cases are retrospective. [Selector and comparison](../code/experiments/ramified_flag_acquisition.py) · [Original frozen experiment](LOWER_FIELD_ACQUISITION_EXPERIMENT.md)

Let π=1−ζ and L_j=π^j L. The selector computes an integer HNF basis of L_j in the input coordinates, restricts G to that basis, and applies exact deterministic Gram-LLL. It selects the shortest of all columns measured in the **original** Gram, breaking a cross-layer tie in favor of the first layer. This costs n full-dimensional reductions, plus polynomial-bit HNF, matrix and energy operations. Each HNF has index 2^(rj) at ring rank r; its entries have polynomial bit length. The returned anchor already attains the reported energy before constructing a field line. Comparing a saved reference shell is a separate operation.

| Layer j | Original minimum words present | Eight original anchors present | All 32 original LLL columns present |
|---:|---:|---:|---:|
| 0 | 64 | 8 | 32 |
| 1 | 64 | 2 | 13 |
| 2 | 64 | 1 | 8 |
| 3 | 64 | 0 | 1 |
| 4 | 64 | 0 | 0 |
| 5 | 0 | 0 | 0 |

Each column counts literal membership, checked by integrality of (1−J)^(−j)x. Nesting proves the subsequent entries remain zero. Every minimum has π-adic depth exactly four in this lattice. At the fourth layer, LLL is presented with a lattice containing the entire shortest shell and none of the original LLL columns. The changing membership explains what the new search makes possible. Whether Gram-LLL selects a minimum at a layer remains an independent condition.

For each of the ten saved cases, the independent audit checked the selected word against both G and the complete original shell. It reconstructed the reported quartic rows as w,J^8w,J^16w,J^24w. Four pivot coordinates determine the rational line coefficients uniquely. Reconstructing each original shortest word with these coordinates gives exactly eight hits on each line. All ten row matrices also have Smith factors (1,1,1,1); on these instances their integer span equals the whole lattice intersection with their rational span. In general the selector constructs the rational span, so integrality of a particular basis needs a separate check. Nine cases already attain the minimum at layer zero. The repaired case is the only strict improvement relative to the root LLL incumbent. [Independent audit](../code/experiments/ramified_flag_membership_audit.py) · [Audit results](../code/experiments/ramified_flag_membership_audit.json)

## A limitation of determinant-based explanations

In physical dimension D=rn write g(L)=det(G)^(1/D). Since [L:L_j]=2^(rj), one has g(L_j)=2^(2j/n)g(L). On a layer retaining a global minimum, its normalized value μ/g consequently falls by a factor at most 2^(2j/n)<4 for 0≤j<n. Since π^n R=2R, the layers after n are integer rescalings of this same period. Searching the full flag cannot transfer the known families of linear normalized minimum into any fixed determinant-ratio guarantee. More generally, if all minima are already outside πL, none of the positive layers can return one as an actual column. The exact computations here give an upper bound from each candidate and verify success with independent ground truth. [Ramified layer identity](BINARY_RAMIFIED_NORMALIZATION.md) · [Dense cyclotomic classes](IDEAL_CLASS_MINIMUM.md)
