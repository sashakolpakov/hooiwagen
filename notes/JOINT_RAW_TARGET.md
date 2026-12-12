# Joint polynomial constraints on an integer score

Fix native input \((n,p,\omega)\), let \(h_j\) be the centered lift of \(\omega^j\bmod p\), and use the ordinary squared coefficient norm. A word at exact grade \(e\) passes the original check precisely when its **integer** score \(\sum h_j x_j\) is a multiple of \(p\). At an internal node with target \(T\) and a fixed division of the grade, let \(A\) be the attainable left scores and \(C\) the attainable right scores. The following query can identify all possible scores in \(A\cap(T-C)\) without constructing either set. It returns an inconclusive result if its projected span has full rank. [Exact replay](../code/experiments/joint_raw_target.py)

## Compiling the child information

Choose a degree \(d\ge0\) and a finite list of positive periods \(\mathcal M\). For an integer \(y\) form the rational vector
\[
 W(y)=\left((y^j)_{0\le j\le d},     (1_{y\equiv c\ (m)},\ y1_{y\equiv c\ (m)})_
                       {m\in\mathcal M,\ 0\le c<m}\right).
\]
Its written dimension is \(R=d+1+2\sum_{m\in\mathcal M}m\). All additive translates of the coordinate functions of \(W\) lie in their rational span. Translation expands the powers binomially, permutes the residue indicators, and adds a multiple of one indicator to its linear term. Reflection \(y\mapsto T-y\) has the same closure property. The periods can share factors.

Build the balanced even/odd coefficient tree. At every node and grade through a cap \(B\), retain at most \(R\) actual scores whose rows are a basis for the span of all attainable rows. The leaf data consist of the permitted integer digits. For an internal node, form the sums of every pair of child representatives over all grade divisions, then keep pivot rows. For each fixed attained right score, linearity of translation lets the left representatives replace all left scores. For each of those representatives the same argument on the right gives precisely the retained candidate sums. This proves equality of spans at every grade, including when distinct words have the same score. Exact minima and maxima of the *integer score* are separate scalar grade tables. In this symmetric alphabet the attainable extrema are \(\pm M\), where \(M\) is the maximum.

## A polynomial naming every common score

Write \(V=\operatorname{span}W(A)\), \(Z=\operatorname{span}W(T-C)\), and \(U=V\cap Z\). Apply the affine reflection to the actual right representatives. Let \(D\) be the subspace of coefficients consisting of the first \(d+1\) coordinates, padded with zeroes on the indicators. Compute
\[
                 D\cap U^\perp = D\cap(V^\perp+Z^\perp).
\]
Concretely, concatenate bases of the two orthogonal complements as columns of a matrix, take the right nullspace of its indicator rows, and multiply by its raw-power rows. Each nonzero output column is the coefficient vector of a polynomial \(P(Y)\) of degree at most \(d\). Every common score \(y\) satisfies \(P(y)=0\), since its feature row belongs to both spans. This space is nonzero exactly when the projection of \(U\) to the raw coordinates has rank less than \(d+1\). Both marginal raw projections may separately have rank \(d+1\).

Take the primitive polynomial gcd of the nonzero columns and extract its integer roots in the joint interval \([-M_L,M_L]\cap[T-M_R,T+M_R]\). A constant gcd or an empty root list certifies no common score. For each root \(y\), recursively price \((e_L,y)\) on the left and \((e_R,T-y)\) on the right. A common root can be spurious. Two actual child witnesses interleave to an original word. The product of exact child counts counts that root, and different roots or grade divisions give disjoint words. An exactly empty child discards a candidate even if its sibling is unresolved. The leaf query tests the signed digit directly. If the coefficient space is zero, this test records an unresolved branch. A global zero count certifies emptiness only after all potentially contributing branches are resolved.

At the root, for each grade split, try every multiple of \(p\) between the summed child extrema. These ranges and all candidate polynomials come from the input. No minimizing target, magnitude or carry is supplied. Positive shells can be tried in increasing order. Once every smaller shell is certified empty, any verified witness on the next shell certifies its optimality.

## Total cost and scope

For \(|h_j|\le p/2\), integer digits satisfy \(\sum |x_j|\le\sum x_j^2\), giving at most \(B+1\) root carries per grade division. Across grades \(1,\ldots,B\) there are \(O((B+1)^3)\) root branches. At most \((B+1)R^2\) candidate rows per node and grade give polynomial-cost precomputation in \(n,B,R,\log p\). Every stored representative is an attained score. Its bit length, and that of its reflected values in reachable queries, is \(O(\log(2+pB))\). Powers, rational nullspaces, gcds and integer roots all have polynomial bit cost in those parameters. This bound uses standard polynomial-time rational polynomial factorization for root extraction.

One internal target has at most \(B+1\) grade divisions, each producing at most \(d\) candidate score pairs when the projected constraint exists. The tree height is \(\log_2 n\). Counting both child calls at every candidate gives the conservative total
\[
   \operatorname{poly}(n,B,R,\log p)\,
           [2(B+1)\max(1,d)]^{\lceil\log_2 n\rceil}.
\]
The same bound pays for unsuccessful probes, which stop at a failure of the projected test. Memoization may save repeated target calls. This is quasipolynomial for polynomial \(B,R\) and polynomial input bit height. Exact enumeration of all attained *scores* is unnecessary. Complete solution of the input is conditional on resolving every branch needed for the claimed emptiness or witness. There is no proved degree or period menu that accomplishes this on all native inputs.

## Native replay

Run `python3 experiments/joint_raw_target.py` with `python-flint`. Use \((n,p,\omega)=(8,113,35)\). The full solver fixes \(d=6\) and periods \(13,17\) once. It compiles all grades through 5 and runs the recursive query, including exact leaf recovery, before the independent enumeration.

| Squared energy | Root grade/carry branches | Named root keys across branches | Verified physical count |
|---:|---:|---:|---:|
| 1 | 2 | 0 | 0 |
| 2 | 3 | 0 | 0 |
| 3 | 8 | 0 | 0 |
| 4 | 13 | 0 | 0 |
| 5 | 16 | 32 | 32 |

All 42 root branches and their descendants were resolved, using 210 internal joins and 124 distinct child target queries. The first recovered word was \((0,1,1,-1,0,-1,0,1)\). Independent exhaustive enumeration confirmed all five counts. The regression also checks 90 small signed-row shells, including repeated leaf scores and composite moduli. Thirty runs returned a certified lower count with unresolved branches.

A separate control uses the winning grade division \((2,3)\) at integer target \(-113\), degree 2, and periods \(7,23\). The children have 24 and 32 distinct raw scores. Both marginal raw projections have rank 3. For each period individually the joint raw projection also has rank 3. To test a stronger control the audit evaluates **all** single-period linear identities at every integer score in the small joint interval. The two periods separately admit 69 and 2 keys. Their intersection is \(\{10,17\}\). With both periods in a single span, the projected gcd is \(Y-17\), with no queried residue class. The recursive physical readout at 17 gives \((-1,0,-1,-1,0,-1,0,1)\), of energy 5 and integer score \(-113\). Here the combined child representatives number 24 and 32, so this fixture establishes stricter joint inference without demonstrating compression of these two particular child sets.
