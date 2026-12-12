# A higher-rank short ball from unary quotients and shifted fibers

Alexander Kolpakov

Let \(L\) have fixed ring rank \(r\) over \(R=\mathbb Z[\zeta_{2n}]\), with positive rational invariant Gram and integral marking, where \(n\ge2\) is dyadic. For a lattice \(M\) in its physical metric let \(g(M)=\operatorname{covol}(M)^{2/\dim M}\). Write \(C=1.96167\). Suppose a saturated marked flag
\[
                    0=L_0\subset L_1\subset\cdots\subset L_r=L
\]
has successive field ranks one and \(a_j=g(L_j/L_{j-1})\ge s>0\), where quotient metrics are ordinary orthogonal projections. For every \(B\le Cs\), the full nonzero physical ball through squared length \(B\) can be listed in bounded-error quantum time \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\). This includes minimum search when the ball is nonempty. The flag may be found from the canonical filtration or by the projective search below. Here \(\beta\) includes the binary lengths of all written data. [Unary ball through \(1.96167\,g\)](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md)

## All lifts of each nonzero projection

Every ordinary sublattice \(D\subseteq L_j\) of positive rank has length normalized determinant at least \(\sqrt{s}\). To see this, intersect \(D\) with the flag and project the consecutive nonzero pieces into the corresponding \(L_i/L_{i-1}\). Each projection contracts lengths because it removes a larger subspace than the one defining the metric of the piece. Its image is a sublattice of a unary quotient. Any unary quotient is Euclidean semistable since the unique first canonical term is invariant under the irreducible scalar isometry. Its ordinary sublattices of rank \(k\) therefore have covolume at least \(a_i^{k/2}\). Multiply these bounds across the pieces. This establishes the hypothesis on the *ordinary* minimum normalized determinant required by the shifted decoder.

At step \(j\), project \(L_j\) to its unary quotient \(P_j=L_j/L_{j-1}\). For zero projection recurse on \(L_{j-1}\). Use the unary theorem to list all nonzero \(z\in P_j\) with \(q(z)\le B\), which is permitted since \(B\le Ca_j\). Such a \(z\) always has \(q(z)\ge a_j\). Pick an integral lift \(w\in L_j\) and let \(t=w-z\in\operatorname{span}_{\mathbb R}L_{j-1}\), identifying \(z\) with its orthogonal representative. The full set of lifts through \(B\) is exactly
\[
          \{w+x:x\in L_{j-1},\ \|x+t\|^2\le B-q(z)\}.
\]
The squared residual is at most \((C-1)s\). Choose the fixed rational \(\gamma=101/100\), for which \(\gamma^2(C-1)<1\). Theorem B(a) on \(L_{j-1}\), with target \(-t\), returns the entire list through a squared radius at least \(\operatorname{nd}_{\min}(L_{j-1})^2/\gamma^2\ge s/\gamma^2\). Keep the points through the actual residual and check their sum with \(w\) in the input. The last rank-one node is handled by the unary theorem alone. Each word appears at the largest index of a nonzero projection. A single nonzero quotient word may have several valid integral lifts. [Published shifted list decoder, Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

Saturation, quotient bases, lifts and orthogonal projections are computed by integer normal forms and rational Gram projection. In particular the target is rational in the kernel basis. Clear a common denominator for each Gram, scaling its squared bounds with it. There are \(r\) unary ball calls plus one shifted call per nonzero returned quotient word. At fixed \(\gamma\) the shifted list size is bounded by a constant, and the unary algorithm charges its entire output. Its bounded-error calls can be amplified by independently taking unions of verified outputs, with a fixed total completeness error. The shifted subroutine has a recognizable failure and a zero-error expected bound. Exact membership and grade checks exclude spurious points. At fixed \(r\), ordinary normal forms along the flag and its rational Schur complements have polynomial bit length in the initial data and flag. A certified algebraic \(s\), such as a determinant root, can be compared by powering. For an integral Gram and no named cap use \(B=\lfloor C\min_j a_j\rfloor\).

## Acquiring a flag

Compute the canonical Harder–Narasimhan filtration of the input. If its successive marked ranks are one, use that flag with \(s=s_1=\operatorname{nd}_{\min}(L)^2\). A semistable block of higher rank can also have a full flag of equal-slope marked subspaces. Compute every equality space in that block and check for a nested chain through the successive field ranks. On such a chain each quotient has the block's squared slope by multiplicativity of covolume. Taking inverse images gives a flag in the original lattice. These are input-only quasipolynomial tests at fixed rank. [Certified filtration and determinant bounds](HN_DECODING_INDEX.md) · [All marked equality spaces](ALL_EQUAL_SLOPE_SUBSPACES.md)

At a supplied \(s\), there is a further input-only search with a measured residue cost. The flag condition is hereditary in saturated \(K\)-subspaces. For \(M\) such a sublattice, intersect a qualifying flag with \(M\). Each nonzero step projects contractively into one unary quotient of the original flag and its image there has full ordinary rank \(n\). The intersection step has squared determinant scale at least that of this quotient. Dropping repeated terms therefore gives a qualifying flag on \(M\).

For a current lattice of rank at least two, a quotient of mark rank one and scale at least \(s\) is equivalent, by duality, to a saturated field line of squared scale at most \(1/s\) in the physical dual. Apply the projective line search there. With \(b_2^\#\) the geometric mean of its first two squared determinant slopes, its cost is \(2^{O_r(h+\log^2(2n))}\operatorname{poly}(\beta)\) for
\[
                    h=\max(0,\lceil n\log_2(1/(s b_2^\#))\rceil).
\]
Choose any returned line passing the determinant test, and take its orthogonal kernel in the current primal lattice. Heredity means that this choice preserves the existence of a qualifying flag whenever one existed before. An empty line list, or a final unary piece of scale less than \(s\), certifies that no such flag existed. Charge the maximum \(h\) along the selected chain, including a failing node. A preset cap on \(h\) gives a bounded-cost version that can decline without deciding flag existence. The original dual bases and determinant bounds on accepted lines control their bit sizes. At fixed \(r\) the repeated intersections and projections preserve polynomial bit bounds. [Computing all eligible projective lines](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md)

## An index-\(2^n\) orthogonal gluing

On the free module \(R^2\), take the integer Gram giving
\[
                 q(x,y)=4q_0(x+y/2)+6q_0(y),
\]
where \(q_0\) is ordinary coefficient energy. The first coordinate axis has squared scale four and its projected quotient has scale six. The intersection argument above, with bounds four and six on their respective factors, also shows that every sublattice of minimum normalized determinant lies in the first axis: any nonzero projected rank increases its lower bound strictly. The canonical filtration therefore finds this flag. Its orthogonal complement in \(L\) requires \(y\in2R\), giving index \(2^n\) for the integral orthogonal sum.

At the integer cap \(B=7\), the nonzero quotient words are precisely the signed units \(y\). Each has two integral lifts of grade seven, \(x=0\) and \(x=-y\). The continuous minimizing coordinate is \(x=-y/2\) and the squared residual of each lift is one. The zero projection supplies the signed units in the first axis at grade four. This verifies completeness on a nonorthogonal input above the previous uniform unary ratio \(1.733615\) times its first slope. [Earlier unary ratio](../../HYBRID_TRACE_LINE_SVP.md)

Multiplicativity gives \(\prod_{j=1}^r a_j=g(L)^r\), so every possible flag has \(\min_j a_j\le g(L)\). In particular even searching over all flags cannot cover the first shell by this criterion on a lattice with \(\mu(L)> Cg(L)\). Such examples exist in the native two-track graph family, where \(\mu/g(L)\) can grow linearly in \(n\). At smaller ratios the input tests above account for the actual flag and for the cost of finding it. [Native high-minimum graphs](NATIVE_GRAPH_HALF_PROJECTIONS.md)
