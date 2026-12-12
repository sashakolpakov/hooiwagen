# Reusing one integral flag across affine carry branches

An exact conductor cut leaves a known affine integer section \(x_0+M\) in the original coefficient space. A surviving grade profile requires \(q(x_j)=e_j>0\) on its active lanes. Enumerating tuples of lane labels is unnecessary once this section is available. Compile a flag of integral dual directions for the section, and follow their affine reading values using the known quadratic cap. The flag depends on the homogeneous lattice and the metric. Every branch reuses it, including branches whose affine origins have no short completion. [How the section is obtained](CONDITIONAL_SECTION_CARRY_CUTS.md)

## Compile the directions before measuring any reading

Use the rational metric \(Q(x)=\sum_j q(x_j)/e_j\), so every eligible physical word has \(Q(x)=a\), where \(a\) is the number of active lanes. More generally fix any rational positive definite metric and a cap \(C\). Start with \(M_0=M\). On its current direction lattice \(M_i\), choose a primitive integral dual reading \(u_i\) by exact Gram LLL of a dual basis. Extend it to the whole real coefficient space via its metric-dual vector in \(\operatorname{span}_{\mathbb R}M_i\). Write \(\ell_i^2\) for its squared dual length. A unimodular dual basis change supplies an integer lift \(v_i\in M_i\) with \(u_i(v_i)=1\), and an exact basis of
\[
                   M_{i+1}=M_i\cap\ker u_i,\qquad M_i=\mathbb Z v_i\oplus M_{i+1}.
\]
Use row HNF to recanonicalize the direction lattice. Its rank drops by one. The metric-dual vectors of the readings are mutually orthogonal, and the matrix \(u_i(v_j)\) is unit lower triangular. These are all the data needed to explore the branches. For a fixed direction lattice the construction uses one sequence of ordinary rational Gram calculations and exact LLL reductions.

In the weighted coefficient metric, the restrictions of the physical coordinate readings span each dual space and have lengths at most \(\sqrt{\max e_j}\). The first LLL dual reading has length at most \(2^{O(D)}\sqrt{\max e_j}\), where \(D\) is ordinary dimension. Since \(\det M_{i+1}=\det M_i\,\ell_i\) in the induced metrics, every direction lattice has covolume of polynomial logarithmic height. The metric and its inverse have polynomial bit bounds in the original data. Normal-form basis entries are bounded by polynomial powers of the corresponding Euclidean covolume via the primitive minors and Cauchy–Binet. Thus the compiled flag has polynomial bit size. The bound does not depend on the numerical size of the allowed reading intervals.

## Affine branches with an exact common energy budget

Let \(Q_0\) be the minimum real energy of \(x_0+\operatorname{span}_{\mathbb R} M\), obtained by orthogonal projection. After readings \(k_0,\ldots,k_{i-1}\), the origin is \(x_\pi=x_0+\sum_{j<i}k_jv_j\). If the current real lower bound is \(Q_\pi\), imposing the next integer value \(k\) in the parameter of \(v_i\) raises it exactly by
\[
                  \frac{(k+u_i(x_\pi))^2}{\ell_i^2}.
\]
For a rational center \(b/d\), \(d>0\), and a rational upper bound \(H\ge0\) on \((k-b/d)^2\), solve the interval by taking the integer square root of \(\lfloor d^2 H\rfloor\). The endpoints are exact even in a degenerate or empty interval. With \(H=(C-Q_\pi)\ell_i^2\) this is precisely the real feasibility test. At the leaf test the original exact grades, integrality and prime membership. Every genuine word through the cap appears. No raw carry or residue is guessed.

One cheap affine strengthening uses \(\sum_h x_{j,h}\equiv e_j\pmod2\) on every lane. These are necessary for the exact squared grades. Intersect the known section with these linear residue tests by integer normal form before compiling the flag. The parity restriction can change the translation and finite index, without increasing rational rank. For a single bit equation, choose any basis row with odd evaluation, add its multiple to the affine origin, cancel the other odd evaluations and double the pivot row. If none are odd, the target parity is forced. This construction neither enumerates digit signs nor alters the exact grades at the leaves.

## Test exact local grades in the projected integer section

At depth \(i\), let \(P_J\) project onto one written lane or a small group of lanes. Precompute the integer image \(L_{i,J}=P_JM_i\) by row HNF. One computes successive images in reverse order by adjoining just the projected lift \(P_Jv_i\). Let \(S_{i,J}\) be the attained classes of the locally eligible exact-grade words in the quotient by \(L_{i,J}\). For an affine prefix to be feasible it must pass
\[
                        P_Jx_\pi+L_{i,J}\in S_{i,J}.
\]
In particular this test includes any torsion in the actual projected lattice. Replacing the image by its rational span or integral saturation can lose the constraint. The test is necessary for the true physical grade because the entire tail projects to exactly this integer coset.

If the local exact-grade source is small, list only its eligible words and take their HNF remainders. An ordinary grade-count DP can cap that list and avoid searching a large empty grade. Alternatively, when the quotient is finite and affordable, run the same grade DP in the quotient. Each physical digit adds its written class. This builds all the attained classes without a physical list. One-lane and pair tables are independent necessary tests. Their costs add. For a group whose projection lattice does not change in the next flag step, the new affine base changes by a projected vector in the same lattice. Its class is unchanged, and the preceding test is inherited. These tests use the original coordinate grades and the compiled integer direction lattice, with no original-prime residue table. Their finite costs include every HNF, retained class, and queried prefix.

For a two-lane test, store the two sets of classes obtained by embedding each lane with zeros in the other. The joint set is their sum in the quotient group. At a requested class, scan the smaller set and test the complementary class in the other. Memoize by the requested class, including negative answers. This pays only for the attained marginal classes and the distinct tested targets. Neither the pair product nor a table of the whole quotient has to be constructed.

A projected grade can also give the supported reading progressions before branching. Enforcing the same attained local word in a Schur energy bound can shorten those progressions further, even when the quotient order is one. Pair coupling certificates identify redundant tests and the case where tree messages solve the entire remaining join. A separate joint modular-grade test uses quadratic forms on the attained parity space. [Pre-child progressions](AFFINE_PRECHILD_PROGRESSIONS.md) · [Schur lane windows](AFFINE_SCHUR_WINDOWS.md) · [Pair coupling](PROJECTION_GLUE_CERTIFICATES.md) · [Mod-four grades](MOD_FOUR_GRADE_MOMENTS.md)

## Input-checkable total search bounds

The flag provides a precise common budget for a bounded-edit search. At step \(i\) prefer the admissible integer nearest \(-u_i(x_\pi)\). A choice at integer distance \(j\ne0\) costs at least \(j^2/(4\ell_i^2)\). Hence the total integer edit distance of every feasible full path is at most \(\lfloor4(C-Q_0)\max_i\ell_i^2\rfloor\). A cap of \(E\) edits enumerates at most \((2D+1)^{O(1+E)}\) prefixes, since each edit of size \(j\) can be encoded by \(j\) signed unit changes to the corresponding reading. Integers outside a declared edit cap may be skipped after checking the closest missed integers. If any feasible real branch was omitted the result is unresolved. A verified full bound or a traversal with no such omission certifies completeness. [Earlier conductor flags with an edit budget](CONDUCTOR_TARGET_FLAGS.md)

A tighter count bound can avoid charging the widest row at every level. Let \(\theta(t)=\sum_{k\in\mathbb Z}e^{-tk^2}\) for \(t>0\). Poisson summation shows \(\sum_k e^{-t(k-\alpha)^2}\le\theta(t)\), because all Fourier coefficients of the periodized Gaussian are nonnegative. Weight each prefix at depth \(j\) by \(e^{-s(Q_\pi-Q_0)}\). Summing the last step contributes at most \(\theta(s/\ell_j^2)\), uniformly in its affine origin. Thus all visited prefixes, including dead ones, number at most
\[
                 (D+1)e^{s(C-Q_0)}\prod_i\theta(s/\ell_i^2)
                 \qquad(s>0).
\]
For a computable upper bound use \(\theta(t)\le \min\{1+\sqrt{\pi/t},1+2e^{-t}/(1-e^{-t})\}\), from the monotone integral and geometric comparison. Rounding a useful \(s\) upward to a power of two grows the exponential factor by at most another copy and decreases every theta factor. A quasipolynomial value of this certificate pays the full search on that section. When the whole profile menu and each reached section satisfy either affordable bound, the aggregate includes the failed profiles and prefixes. The determinant and parity arguments do not force these bounds on every input.

## Native replay

The blind replay tries the signed conductor cuts on all 494 positive grade profiles through cap eight on \((n,p,\omega)=(16,47809,21588)\). It compiles one flag per surviving integer section and uses the exact projected-energy recursion, followed by the physical grade test. The original native row is retained in the integer basis when the cut has not absorbed it. A separate two-half check audits the entire result. [Replay](../code/experiments/affine_residual_carry_search.py)

| Continuation after the signed cuts | Compiled flags | Affine visits | Parameter leaves |
| --- | ---: | ---: | ---: |
| Direct affine search | 494 | 32,435 | 986 |
| Lane parity, then affine search | 214 | 7,240 | 91 |
| Conditional renewals, fixed modulus 53, lane parity, then affine search | 114 | 759 | 91 |

All three continuations recover the complete 32-word first shell by exact grade checks and orbital restoration. Parity alone rejects 280 profiles and gives genuinely translated sections in 145 others. The four winning direction ranks are still 14. Every feasible path on each of these four parity flags has certified edit budget at most six. The observed maximum among the retained winning representatives is four.

The fixed-modulus continuation chooses that modulus as in the diagnostic setup of the earlier section replay and applies it across the whole profile menu. It charges the same 57 gate builds and 2,428 gated LPs, in addition to 3,124 ungated LP proposals. The full affine continuation resolves the three ranks above four that remain after the mod-53 pass without pair tables or modulus escalation. The third line isolates the affine work. The complete gate construction and proposal counts are separate costs. [Gated work counts](CONDITIONAL_SECTION_CARRY_CUTS.md#blind-auxiliary-gate-replay)

The optional theta audit checks the input-computed upper bound on every affine walk. On the degree-sixteen input a finite dyadic menu certifies at most 134,322 aggregate visits for the parity-only continuation and at most 11,616 after the fixed-modulus continuation. The observed respective counts are 7,240 and 759.

A separate eight-lane check uses \((n,p,\omega)=(64,67073,1266)\), the ordinary unshifted conductor cuts, and the strict cap four from an LLL incumbent of energy five. The parity and affine walk recovers all 128 degree-four shortest words, including profiles of residual rank 32. Independent matching of disjoint signed-unit words through grade two audits the result. That audit covers every possible nonzero native word through four because a lone magnitude-two digit cannot be native. The walk visits 1,012,028 prefixes. One-lane quotient guards reduce that to 451,420, with 23,424 HNFs, 206,956 retained projection entries and 210,602 guard queries. One-lane and factored two-lane guards together visit 349,653 prefixes and charge 50,784 HNFs, 967,205 retained marginal projection entries, 716,444 guard queries and 711,129 pair lookup steps on 143,234 memoized pair targets. These are preparation and search work counts on the finite input.
