# Root review of the sparse orbit processor

The root fully read the following saved notes, including their scope and
cost statements:

- `ORBIT_FRAME_RANK_AND_SELECTION_AUDIT.md`
- `SPARSE_ORBIT_SUBSET_VALUE_AND_READOUT.md`
- `EXACT_SMALL_ORBIT_EDGE_GATE.md`

The frame counterexample and its six mixed-pair repair are correct.
The counterexample is an easy, unisolated canonical input; it refutes
the inference from full passing span to all-branch rank, not sparse
tensor methods in general. A product of pair equations really does
cut the displayed planes to coordinate lines in that example.

The exact subset ideal follows from the already reviewed simultaneous
local attainers for the full orbit. The subgroup formula has the
correct factor h: grouping the h embedding coordinates into s Fourier
classes gives row energies h times the class sums. It is not a sharp
formula for arbitrary subsets.

The hypergraph condition is both necessary and sufficient for its
asserted support bound, and its explicit verification fits the stated
budget. Saturated inverse images have rank (r-1)h+t for one row and
rank at most rt for an E-independent r-row frame. The largest block
therefore has ordinary child dimension at most 2rt. The direct LLL
enumeration argument supplies 2^O((rt)^2) exact terminal work with a
fixed polynomial dependence on written coefficient height.

The small-edge projection is exact: K=P G^-1 P^T is positive definite
and the least original energy at output y is y^T K^-1 y. The two
weak inequalities encode failure of the strict gate, including exact
equality. The Gaussian ideal norm is the correct squared-value
threshold. At most 2s real variables and degree 2s give s^O(s)
structural decision cost using the cited existential real-algebra
bound. This is a theoretical cost, not a practical QE implementation.

These are unconditional certificate-processing statements. None proves
that an adequate frame or support cover exists for every input. In
particular a finite priced search is not itself a successful uniform
selector. The peer is separately checking an obstruction to the
single-orbit scalar-product family on canonical unitary ideals;
any verified limitation must retain that family restriction.

The experiment auditor subsequently completed a separate full-text
[independent review](SPARSE_ORBIT_READOUT_INDEPENDENT_AUDIT.md), which
the root also fully read. No arithmetic experiment, source import,
seal, historical verifier or candidate run was performed for these
reviews.
