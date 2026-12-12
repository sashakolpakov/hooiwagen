# Interleaved balanced pairs and the size of the native first shell

Let \(P=\{f\in\mathbb Z^n:\sigma(f)=0\}\), where \(\sigma(f)=f(\omega)\bmod p\) is the original native syndrome. Work at the true positive squared minimum \(B\), let \(h=\lceil B/2\rceil\), and put \(\mathcal H=\{u\in\mathbb Z^n:q(u)\le h\}\). The shell is \(\mathcal S=\{f\in P:q(f)=B\}\), of size \(N_B\). Use the indicator
\[
               A(u,v)={\bf1}_{u,v\in\mathcal H,\ u-v\in\mathcal S}
\]
on the \(2n\) scalar digits. Its two natural layouts can have very different tensor rank. The lower bound from allocating one whole half before the other counts the many legal splits of a single shortest word. In a layout keeping each pair \((u_i,v_i)\) together, the full tensor rank can instead be bounded using just the number of actual shortest words. [Separated half-pair bound](BALANCED_HALF_TENSOR_RANK.md)

## Complete-site cut ranks and an input-only canonical split

At a cut of a complete-site order let \(S\) be its left sites and \(T\) its right sites. Put \(f=u-v\). Group the left records by \((q(f_S),\sigma(f_S))=(e,b)\) and the right records by the complementary key \((B-e,-b)\). Inside a block, the remaining test consists exactly of the two half-energy inequalities. Thus its row types are \((q(u_S),q(v_S))\), and the column types are \((q(u_T),q(v_T))\), all coordinates at most \(h\). The exact block matrix comes by duplicating rows and columns of the corresponding \((h+1)^2\)-by-\((h+1)^2\) energy matrix. It has the rank of the compressed matrix on reached types. Since every original shortest word has a balanced split, its original-word key block occurs in the pair matrix. Consequently if the original grade-\(B\) indicator has cut rank \(K_S\), the interleaved pair indicator has rank between \(K_S\) and \((h+1)^2K_S\). The original cut rank is exactly the number of nonempty \((e,b)\) blocks, because each such block of its indicator is all ones. In particular \(K_S\le N_B\).

A deterministic canonical split controls multiplicity when a transfer needs only one path per physical word. Read a word \(f\) of exact grade \(B\) in any fixed coordinate order. Assign whole coefficients to \(u\) while its accumulated energy \(e\) stays below \(B-h\). If the next coefficient makes \(e\) enter \([B-h,h]\), send all following coefficients to \(-v\). At a strict crossing with next digit of magnitude \(c\), the two remaining capacities are \(h-e\) and \(h-(B-e-c^2)\). They are nonnegative and sum to \(2h-B+c^2\ge c^2\). An integer split of \(c\) under their square-root capacities exists, by the square-capacity inequality. Use the least admissible portion on the left, with the sign of the original digit. Send the remaining portion and the suffix to \(-v\). For \(B=1\), one may start already in the legal interval and send the entire word to \(-v\). This computes a valid pair at every grade-\(B\) integer word. The map is injective because \(f=u-v\). Its edge updates use the current prefix energy and a finished flag, so it is a written finite-state map of width \(O(B+1)\). An additional exact-grade counter can enforce the source grade when needed. [Integer splitting inequality](BALANCED_SPLIT_SHELL_COUNT.md)

Substituting these outputs into any complete-site pair tensor train gives an original-word train with the product of the original bond size and the finite-state width. Its absolute squared error on the original grade is at most the original error on all balanced pairs. Conversely, on the canonical pair graph substitute \(f_i=u_i-v_i\) into an original-word train and recognize the canonical allocations with the same finite-state map. This preserves unnormalized squared error on the canonical source. These comparisons concern the representation burden once a tensor is given. They do not find a positive tensor or decide first-shell occupancy.

## Absolute error on the original words

Fix any order of the original coordinates. Partition the entire integer grade \(q(f)=B\) by the first pivot at which the prefix energy strictly exceeds \(B/2\), the pivot digit \(c\), and the prefix energy \(j\) immediately before the pivot. There are at most \(G=n(2\lfloor\sqrt B\rfloor+1)(B+1)\) classes. At the cut before a class's pivot its domain is a rectangle. The left word has energy \(j\le B/2\), the pivot is fixed to \(c\), and the free right word has energy \(B-j-c^2<B/2\). Every entry of that rectangle belongs to the specified first-crossing class, so the rectangles are disjoint as sets of physical words even though their cuts may differ.

In each rectangle the native indicator consists of all-ones blocks keyed by the left syndrome, with the pivot contribution added to the matching rule. Each block has at most \(M^2=(2n+1)^2\) entries. Indeed within either side two members of the same syndrome differ by a nonzero member of \(P\) and have energies at most \(B/2\), so they are pairwise obtuse. Each block has a single nonzero squared singular value, between one and \(M^2\). For any tensor of cut rank at most \(R\), a restriction to a rectangle still has rank at most \(R\). Summing the squared-error lower bounds over the disjoint rectangles gives
\[
           E \;\ge\; \max\{N_B/M^2-G R,\; N_B-G R M^2,\;0\}.
\]
Here \(E\) counts only the absolute squared error on the exact grade, including both the native words and foreign words at that grade. The first bound counts singular values of size at least one. The second subtracts at most \(R M^2\) from the squared Frobenius norm of each rectangle. Pullback through the canonical split gives the same bounds on a complete-site pair train after replacing \(R\) by its bond rank times the transducer width.

For example, let \(K\) be a scalar native filter with \(K=1\) on native words and \(0\le K\le\varepsilon<1\) on foreign words. If an inverse candidate \(C\) gives \(A=1-(1-K)C\), then \(A=1\) on the native words and \(\sum_f(1-K(f))|A(f)|^2\) bounds the grade error from above after division by \(1-\varepsilon\). In a common order, \(A\) has bond rank at most \(1+(1+R_K)R_C\). Low-rank inverse learning with small absolute residual therefore entails a sparse physical shell in the quantitative sense of the bound.

## A necessary sparsity condition for every scalar order

Write \(J=2\lfloor\sqrt h\rfloor+1\), \(U=1+2n+B\), and \(M=2n+1\). The distinct elements of any half-energy syndrome fiber number at most \(M\), by the obtuse bound. Suppose a tensor train in any fixed scalar order on the \(u_i,v_i\) has maximum bond rank \(R\), and squared error \(E\) on the feasible pair domain \(\mathcal H^2\). Entries on infeasible pairs need not be charged.

At a cut let \(X\) consist of the physical sites with one scalar digit on each side. For any \(f\in\mathcal S\), some orientation \(X_0\subseteq X\) of the crossed sites satisfies
\[
      W(f|_{X_0})\ge \sqrt{W(f|_X)},\qquad
      W(f|_Y)=\prod_{i\in Y}(1+|f_i|).
\]
After exchanging sides if needed, the varying \(u_i\) of \(X_0\) are on the left and the varying \(v_i\) are on the right. The full integer allocation bound gives at least \(W(f)/U\) valid sign-consistent pairs with difference \(f\). Group by the allocations outside \(X_0\); there are at most \(W(f)/W(f|_{X_0})\) groups. One group therefore contains at least \(W(f|_{X_0})/U\) such pairs. Pin every scalar digit outside \(X_0\) to its value in this group. Every remaining row-column combination of the resulting feasible rows and columns is still in \(\mathcal H^2\), since the varying \(u\)-digits are all on the left and the varying \(v\)-digits all on the right. Equality of original syndromes makes the restricted indicator block diagonal up to permutation. The witness pairs have different left allocations, and at most \(M\) of these left half words occur in one label. The restricted matrix has at least \(W(f|_{X_0})/(UM)\) nonzero label blocks. Each contributes a singular value at least one, so rank-\(R\) error on that rectangle is at least \(W(f|_{X_0})/(UM)-R\). This proves the simultaneous bound
\[
                  W(f|_X)\le [UM(R+E)]^2
                  \quad\text{for every }f\in\mathcal S\text{ and every cut}.
\]
In particular the number of active crossed sites is at most \(s=\min(n,\lfloor 2\log_2(UM(R+E))\rfloor)\).

Choose the canonical allocation in the physical order of the second occurrences of the \(u_i,v_i\) letters. For any original grade-\(B\) word, use the cut immediately before the first second occurrence at which the completed-site energy would exceed \(B/2\). The next site is crossed. Group the canonical pairs by this cut, the already completed energy \(j\le B/2\), and the values of both digits at every crossed site. Denote by \(G'\) the number of groups meeting the native shell. Since a crossed site outside the physical support has canonical digits \((0,0)\),
\[
                 G'\le 2n(B+1)\sum_{i=0}^s \binom ni(J^2-1)^i.
\]

Each group is rectangular at its cut. The completed sites form a physical prefix. It has not undergone a digit split, and its transducer state is fixed by \(j\): it is finished exactly when \(j=B-h\). Hence its left canonical allocation depends only on the left difference word. All later allocations depend only on the right difference word, the fixed crossed difference digits, and the shared state at \(j\). Combining any reached row and column reproduces that same canonical allocation, since their crossed digits agree with the pins, and gives energy \(B\) since the completed-left and crossed energies are fixed. The combined pair stays in the group and in \(\mathcal H^2\). Its unstarted right sites have difference energy below \(B/2\), because the crossed pivot alone makes the completed energy exceed \(B/2\). Both free sides have at most \(M\) differences per syndrome. Canonical uniqueness on each side therefore bounds each matched syndrome block by \(M^2\) entries.

The rectangles are disjoint as sets of feasible pairs, because the first crossing, \(j\) and the crossed assignments are determined by the full pair. They cover the canonical split of every shortest word. Summing their rank bounds gives
\[
              E\;\ge\;\max\{N_B/M^2-G' R,\;N_B-G' R M^2,\;0\} .
\]
This conclusion still charges error only on feasible pairs and uses no limit on how many allocations have the same difference word.

When \(B\) is polynomially bounded, quasipolynomial \(R+E\) therefore implies quasipolynomial shell size on **any** scalar ordering. Conversely, a quasipolynomial shell size implies that there exists a complete-site ordering with quasipolynomial exact rank by the preceding upper bound. These are bounds on existence, with no promised efficient construction from the native prime. Even for a sparse shell a half-first ordering can have exponential rank because of the first, crossed-site test.

## Exact finite check

The replay enumerates the first shell independently on the previously studied degree-eight input \(p=881,\omega=767\). At \(B=7\) there are 16 native words and 1120 balanced pairs. The peak bond rank is 92 in the complete-site order, 736 half-first, 146 under a one-site lag, and 594 when opposite positions are paired. The complete-site canonical source has peak rank 16. With each order the replay verifies distinct legal canonical splits for all 5504 physical grade-seven words and checks their entire first-crossing partition for rectangularity. For the complete-site order it also computes the ranks from the compressed energy and syndrome blocks and checks equality with the direct ranks. [Replay](../code/experiments/interleaved_native_shell_rank.py)
