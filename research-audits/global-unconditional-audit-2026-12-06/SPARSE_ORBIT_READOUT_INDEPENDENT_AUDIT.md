# Independent review of sparse orbit support and terminal readout

The full saved texts of
[the frame audit](ORBIT_FRAME_RANK_AND_SELECTION_AUDIT.md),
[the subset/readout composition](SPARSE_ORBIT_SUBSET_VALUE_AND_READOUT.md)
and [the exact Gaussian small-edge gate](EXACT_SMALL_ORBIT_EDGE_GATE.md)
pass independent review. No candidate, norm, executable source or
historical computation was run.

The frame statement distinguishes ordinary dual-span rank from the
required rank in EVERY factor-choice branch. Its canonical E=Q(zeta8),
rank-two example is exact: primitive Gaussian normalization and the
average dual energy force every cap-one passing covector to be a
coordinate row. The full passing span has dimension four, while its
two orbit equations leave four two-dimensional planes. The six mixed
coordinate-pair products have unit value ideal and Fock norm 1/2;
their common zero set is the four axes. This is an unisolated easy
example and does not assert a post-isolation or general tensor barrier.

The simultaneous local attainers from the complete-orbit theorem also
attain every subset, proving the exact subset ideal A^s. The covector
Gram h*Tr(a*zeta^(j-k)), its permanent/s! norm, and all normalizing
powers agree. For a subgroup or coset, grouping embeddings modulo the
subgroup size gives mutually orthogonal covector groups of squared
dual length h*A_c. Fourier orthogonality and AM--GM give the claimed
sharp value, attained in one group's dual direction. This does not
assign that formula to arbitrary subsets.

The hypergraph condition is exactly checked by all (t+1)-subsets.
Padding smaller supports gives binomial(h,t) children, and the
unconstrained E-kernel contributes (r-1)h to their F-rank. Stabilizers
prevent an automatic division of the child count by h. At F=Q(i),
an E-independent r-frame makes the full trace-coordinate map an
F-isomorphism, so intersecting the r support covers gives ordinary
dimension at most 2rt, with direct original-coordinate saturation.

The terminal exact solver is fully priced. Under delta=3/4 LLL,
B_i>=2^(-(i-1))*B_1. Backward enumeration with radius squared at most
B_1 therefore has at most 2^O(i) choices at level i, independent of
the rational center. Its complete tree has 2^O(d^2) nodes. This is
an elementary exponential-in-small-dimension algorithm, not an exact
SVP oracle or a claimed fast unrestricted child solver. The covector
and child heights are explicitly charged. The Parseval support
criterion K_beta<t+1 and its distinction from K_beta<h also check.

For the exact small-edge gate, P_S has full real row rank 2s.
K_S=P_S*G^(-1)*P_S^T is positive definite and the displayed projected
quadratic form gives both the exact minimum preimage energy and an
attaining ambient preimage. Two weak polynomial inequalities therefore
test whether the normalized product reaches one on the compact ball.
Equality is a refusal; no integer counterexample is inferred from an
ambient feasible point.

The auditor independently opened
[De--Diakonikolas--Servedio, Theorem 7.8, printed page 33](https://www1.cs.columbia.edu/~rocco/Public/dds-khintchine-journal.pdf).
Its stated bound has a fixed polynomial dependence on coefficient bit
length and ((number of polynomials)*(maximum degree))^O(number of
variables). Applied to the two inequalities in 2s variables of degree
at most 2s, including the 2^s-term written product, this gives the
claimed s^O(s) bit-polynomial decision bound. The inaccessible original
Renegar paper is not claimed to have been independently read.

The combined operation fully prices testing a supplied finite frame,
checking its support cover, acquiring the children and solving them.
It still does not acquire a uniformly successful frame on every input.
No implementation of real quantifier elimination, new experimental
result or unrestricted QP SVP theorem is asserted.
