# Use attained lane energy before entering an affine child

A lane grade and the shared real energy cap can eliminate a reading even when its entire projected residue bucket passes. At a node of an integral flag write the current section as \(x+M_i\) and the next one as \(x+kv_i+M_{i+1}\). The cap is measured in the original positive definite metric \(Q\), with diagonal lane weights in the replay. A local table contains the actual possible integral words on a chosen lane or lane group. The following test uses no representative of the unknown full word. [Integral flags](AFFINE_RESIDUAL_CARRY_SEARCH.md) · [Cyclic buckets](AFFINE_PRECHILD_PROGRESSIONS.md)

## A quadratic window for each attained local word

Write \(W_i=\operatorname{span}_{\mathbb R}M_i\), let \(z\) be the closest point to zero in \(x+W_i\), and extend the new primitive reading \(u_i\) by its metric-dual vector in \(W_i\). Its squared dual length is \(\ell_i^2\). Put
\[
 D_i=Q^{-1}u_i^{\mathsf T}/\ell_i^2,\qquad t=k+u_i(x).
\]
The closest point in the real child is \(z+tD_i\), and its energy is \(Q(z)+t^2/\ell_i^2\). These real centers update along the already known readings by adding exactly \(tD_i\).

Let \(P_J\) be projection onto the chosen physical coordinates. Take independent coordinate positions \(I\subset J\) for the real tail projection \(P_J W_{i+1}\). They can be the pivot columns of the row HNF of \(P_JM_{i+1}\). The map \(P_I\) is then one-to-one on the real image of the full projection. With the later directions \(D_h\) from the same flag, define
\[
       H=\sum_{h>i}\ell_h^2(P_I D_h)(P_I D_h)^{\mathsf T}.
\]
Their directions are pairwise \(Q\)-orthogonal, with lengths \(1/\ell_h\). The matrix \(H\) is positive definite on the retained positions. It is the Gram of the restricted readings in the dual metric of \(W_{i+1}\). It and its inverse depend on the flag, not on \(x\). For an empty image use an empty matrix.

Consider an actual word \(w\) on \(J\). The cyclic check first restricts \(k\) to those making \(w-P_J(x+kv_i)\in P_JM_{i+1}\). A common parent bucket, when it exists, gives one progression or one literal reading. For these \(k\), the desired difference from \(P_J(z+tD_i)\) is in the real image. Its energy in the least real tail correction is the least squared norm of a vector in \(W_{i+1}\) with specified independent readings. Solving this minimum by its Gram gives the true real cost of imposing the entire lane word,
\[
  Q(z)+t^2/\ell_i^2+(w_I-z_I-tP_I D_i)^{\mathsf T}
                             H^{-1}(w_I-z_I-tP_I D_i).
\]
Completing the square in \(t\) gives an exact integer interval. Intersect it with the progression. Union the intervals within each residue class and enumerate the disjoint pieces, or use the cheaper ordinary progression as the driver and test these new windows on its readings. Work before choosing a driver is polynomial in the local bucket size and the bit lengths, including when an unclipped interval has exponentially many integers. Only branches supported by some **same** lane word, both for the projected lattice and for real energy, must be considered. That same word supplies two necessary conditions. Its cheap real lift can be different from its integral lift in the full section.

## Combine lower costs without a product of lane tables

For each selected group \(j\), let \(S_j\subseteq W_{i+1}\) be the \(Q\)-orthogonal complement of the kernel of its local projection in the real tail. Denote its orthogonal projector by \(E_j\). If a full admissible word uses a tail correction \(y\) from \(z+tD_i\), the local Schur cost for its actual local word is exactly \(\|E_j y\|_Q^2\). Consequently every written nonnegative set of weights with \(\sum_j\lambda_j E_j\preceq I\) in the \(Q\)-metric gives a common bound
\[
 Q(z)+t^2/\ell_i^2+
    \sum_j\lambda_j\min_{w\text{ in parent bucket }j}
       (w_{I_j}-z_{I_j}-tP_{I_j}D_i)^{\mathsf T}H_j^{-1}
                       (w_{I_j}-z_{I_j}-tP_{I_j}D_i)\ \le C.
\]
The matrix inequality is an exact rational test on the tail space. For example disjoint physical groups whose tail images are orthogonal can all get weight one. Dropping the individual child residues from the inner minima weakens the bound and permits cheap joint construction. The separate arithmetic filters still apply. An empty parent bucket rejects directly.

In each minimum the curvature in \(t\) is the same for all its words. After subtracting this common quadratic, take the lower envelope of lines by sorting their slopes and removing redundant segments. Each line appears on at most one interval, so the combined sum has at most the sum of the parent bucket sizes in breakpoints. On each piece the test is one positive-leading-coefficient quadratic inequality. Thus the whole coupled real test produces a union of at most linearly many intervals without listing tuples of lane words. Overlap endpoints and the square bounds on the integer readings are handled exactly. This construction also applies to each element of a written menu of certified weights. The replay below implements the single-group optimization, not the multi-group envelope.

## Replays and the all-input question

The arithmetic replay compares 300 unions of progressions with direct enumeration and 120 rational lane-window calculations with independently constrained affine quadratic minimization. A control with interval radius \(10^{80}\) has one lane with quotient order one. Its two possible lane words each exhaust the available budget, so the only surviving reading is zero. No integer in the rest of the interval is visited. [Replay](../code/experiments/affine_schur_windows.py)

On degree 16 at \(p=47809\), singleton pre-child progression and factored pair guards visit 5,223 prefixes. Combining them with one Schur lane per eligible depth visits 2,884, including all 32 independently verified minimum words. It compiles 5,696 lane projections, stores 114,256 local entries, and evaluates 55,964 local quadratics. Pair lookup steps are reduced from 44,005 to 19,511. The input policy uses a largest curvature increase among the lanes with tables of at most 64 words, finite cyclic order and nonzero tail projection. It is fixed before traversing that flag.

On degree 64 at \(p=67073\), the same comparison reduces visits from 323,421 to 112,617 and pair lookup steps from 711,129 to 241,940, preserving all 128 independent audit words. The Schur version compiles 18,848 lane projections, stores 301,568 local entries, and evaluates 1,500,878 quadratics. These operations have different costs, so counts alone give no elapsed-time gain. The ordinary pair and quotient preparation is still charged.

This test can cut even when the next projected quotient is trivial. It cannot eliminate a prefix that actually has an integral word of the exact grades in the saturated real section and independent integer repairs preserving each tested projection. Such a word meets the real cap simultaneously and supplies a local entry to every tested group. The independent visibility obstruction shows that entire exact-grade families can persist in that situation, even at an empty native cap. Thus a global arithmetic test or a change of flag is necessary on those families. [Visibility and branch lower bound](LIVE_PRIME_SHELL_BRANCHES.md)
