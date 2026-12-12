# Preparing a matched native residue from two child spectra

At a conductor split, write the prime check at a supplied parent residue as equality of child labels in \(\mathbb F_p\). A translation absorbs the parent residue. Suppose physical energy is additive in the two disjoint coefficient blocks. Fix grades \(b_L,b_R\) with positive sum at most \(T\). The construction computes a list of shared labels *before* selecting a label or a physical completion. When the list is nonempty, the resulting pure state has unit probability on native words of that grade. Its cost depends on the two input feature spaces and their moments.

## A child at an unspecified residue

Let the child's contributions be \(E(x)\bmod p\). The other child uses its own signed row and offset. Choose any known \(\lambda\ne0\bmod p\) and \(d\in\mathbb Z\). Use an integer lift of \(\lambda E(x)+d\), preferably with centered coefficients, and adjoin an independent integer wrap. Write
\[
             z=\widetilde{\lambda E}(x)+d-pw.
\]
The proposed child reading at common label \(r\) is \(u=\operatorname{center}_p(\lambda r+d)\). The finite input wrap interval must cover every canonical wrap through the cap. It follows from coordinate ranges or Cauchy–Schwarz. A genuine pair \((x,u)\) determines one wrap. Children may use different units and offsets.

On an independent trial domain, let \(q=q(x)\), and choose an input feature column \(v(x,w)\). Remove dependencies using the kernel of the Gram matrix \(G=\sum vv^t\). For the selected child grade \(b\), price
\[
  F_b(u)=\sum [1-(q-b)^2-(z-u)^2]vv^t,\qquad
  Z=\sum z vv^t .
\]
An ordinary energy transfer restricted to the grade \(q=b\) may instead drop the first square. For monomials in \(q,z\) of degree at most \(k\), joint raw moments and prefix moments on independent physical and wrap intervals have polynomial bit cost in \(k\) and the input size. The full-height version keeps the energy square. Its coordinate update translates each additive register and uses signed-interval power sums. For general features charge their Gram and prefix costs explicitly. [Moment transfer](PACKED_GRAPH_STATE.md)

Features chosen as polynomial functions of the unknown residue are covered by putting their coefficient functions in this space. For example \(v_j(x,w;u)=\sum_{a=0}^D u^a v_{ja}(x,w)\) adds at most \((D+1)\) columns per feature. More generally the scalar coefficient values can themselves be centered modular readings of the unknown residue. The test searches the full known coefficient span. A successful direction always passes physical verification, including any direction that came from enlarging the space.

## Acquiring both labels and physical words

If \(c^tF_b(u)c>0\), the trial function \(f=c^tv\) satisfies
\[
 \|(z-u)f\|^2+\|(q-b)f\|^2<\|f\|^2.
\]
Project multiplication by \(z\) orthogonally to the feature space. Projection contracts the left residual. The spectral theorem puts a generalized eigenvalue of \((Z,G)\) within distance strictly less than one of \(u\). At most two integer readings per eigenvalue qualify. Isolate the real roots of \(\det(Z-tG)\), take their neighboring integers in the canonical range, and test rational inertia of \(F_b(u)\). One can widen each isolating interval by a fixed extra unit and discard false candidates by the same inertia test. On a positive eigenvalue of the guard, rational symmetric elimination supplies a positive rational direction. Convert accepted \(u\) back to \(r=\lambda^{-1}(u-d)\bmod p\). All the positive directions at all residues were tested at polynomial bit cost in the paid feature size and moments.

Intersect the two lists in the original common label. For each surviving label choose a canonical positive rational direction on each side. With that direction fixed, a prefix's signed price is the sum of its child prices. A positive prefix has a positive successor. Bisect digit intervals, taking the first positive successor in fixed order. At a full physical word the sum over wraps can be positive only if some trial has \(z=u, q=b\), since the guard is an integer and its only positive value is one. This yields an actual native pair at the requested grades. All tests and searches used the input, grades and feature spaces.

Sort the common labels, prepare a uniformly random rank coherently and compute both canonical children reversibly. The pair recovers the label from either physical evaluation, so the rank, label and work may all be erased. This gives a pure equal-amplitude state on distinct physical words of the exact combined grade. Grades can be included in the key when their sum is fixed, since one physical member recovers both. A single common label suffices. No acceptance or amplitude penalty proportional to the total number of residues enters. For native \(T=O(n)\) all child grades through the cap can be tested. If acceptance at the least tested grade is to certify shortestness, all smaller grades require a separate exclusion or a sufficient coverage theorem.

## Excluding residue intervals

For the explicit columns \(v=(q^az^c)_{a,c}\), a true record at \((b,u)\) contributes the known vector \(v_0=(b^a u^c)_{a,c}\). Therefore \(G-v_0v_0^t\) is positive semidefinite at every occupied residue. This necessary test is valid even with all dependent columns retained. The entries are rational polynomials in one variable \(u\). A symmetric matrix is negative semidefinite precisely when all coefficients of its monic characteristic polynomial are nonnegative, since its eigenvalues are real. Apply this to the *negative* of the test matrix. Isolate all roots of its nonzero coefficient polynomials and test intervals and roots separately to recover every admissible integer interval, with bit cost polynomial in the matrix dimension, degrees and input height. The signed acceptance matrix admits the same univariate treatment.

If the two outer lists use the same affine reading, intersect their integer intervals directly. For different units, each pair of intervals requires finding \(u_L,u_R\) in their respective bounds with \(u_R=au_L+c+pw\). This is integer feasibility in fixed dimension, including when \(a\) is large. If no outer pair meets, the original grades cannot join. An actual residue can pass both outer tests and both signed inner tests can still fail. The cost claim supplies a complete inner/outer decision on inputs where each required lower grade is excluded and a first-shell shared residue has a positive child direction on both sides. It gives no uniform bound on the needed feature order.

## Exact replay

In degree four with \(p=17,\omega=2\), the native input word \((1,2,3,0)\) supplies cap 14. A fixed degree-eight space of integer child readings, with eligible physical trials grouped by ordinary energy, considered every energy split through the cap. Eighteen nonempty grade matrices yielded 129 integer-neighborhood tests. Before enumerating the original shell, the two spectra acquired the four labels \(-8,-2,2,8\) at child grades \((4,1)\). The state prepares four native words of squared length five, including \((0,0,-2,1)\). Thirty-four signed prefix prices reconstructed all four. The independent original-lattice audit found eight shortest words at five. The displayed preparation has exact mass one on that shell and support four. [Executable replay](../code/experiments/conditional_residue_spectra.py)

## Many coarse readings identify an exact label

Let a single child observe several gauges \(z_j=\widetilde{\lambda_j E}(x)+d_j-pw_j\) with independent input-bounded wraps. At a proposed label put \(u_j(r)=\operatorname{center}_p(\lambda_jr+d_j)\). For any trial, \(z-u(r)\) lies in \(\Lambda=p\mathbb Z^t+\mathbb Z(\lambda_1,\ldots,\lambda_t)\). Choose radii \(\Delta_j>0\) for which every nonzero \(v\in\Lambda\) satisfies \(\sum_j(v_j/\Delta_j)^2\ge1\). Then
\[
  1-(q-b)^2-\sum_j (z_j-u_j(r))^2/\Delta_j^2
\]
has positive value only on the exact physical grade and exact common label. The previous extraction and preparation apply to this guard. The same feature direction must pass all quadratic terms together.

There is a choice with wide radii for every sufficiently large prime. Given \(2\le t\le\log_2 p\), let \(\beta\ge2\) be an integer near \(p^{1/t}\), take \(\lambda_j=\beta^{j-1}\bmod p\), and use the common radius
\[
                   \Delta=\min\{\beta^{t-1},p/(\beta+1)\}.
\]
Choosing the ceiling gives \(\Delta\ge p^{1-1/t}/3\). If all \(|v_j|<\Delta\), then \(|\beta v_j-v_{j+1}|<p\), and the congruences force \(v_{j+1}=\beta v_j\). The final inequality \(|v_t|<\beta^{t-1}\) gives \(v_1=0\), proving separation. Both the gauges and their common radius come from the input.

Compress multiplication by each \(z_j\) on the same feature space of rank \(s\). A positive signed direction puts every \(u_j(r)\) within \(\Delta\) of one eigenvalue of the respective operator. For each of at most \(s^t\) spectral tuples, record integer intervals by outward rational root enclosures and intersect with the canonical range. Each integer
\[
             k_j=(\beta u_j-u_{j+1})/p
\]
can take at most a constant number of values. Its range has width at most \(2\Delta(\beta+1)/p\le2\), up to the chosen rational enclosure error. For fixed \(k_1,\ldots,k_{t-1}\), each \(u_j\) is an explicit affine function of \(u_1\). Intersect their interval bounds on \(u_1\). The last interval allows at most a constant number of integers since \(\Delta\le\beta^{t-1}\). Test every proposed label by exact signed inertia. The cost is \((Cs)^t\) times polynomial bit work, independently of the numerical widths. With different offsets \(d_j\), replace the numerator of \(k_j\) by \(\beta(u_j-d_j)-(u_{j+1}-d_{j+1})\). For other diagonal shapes and gauges, packing in the scaled lattice bounds the number of points in one box by \((1+2\sqrt t)^t\). Fixed-dimensional lattice enumeration provides a search with an additional dimension-dependent cost.

Mixed moments of \(q,z_1,\ldots,z_t\) on independent digit and wrap boxes cost \((k+1)^{O(t+1)}\) times polynomial bit work for total degree \(O(k)\). This allows quasipolynomially priced choices for which every gauge has exponentially large uncertainty in integer units. The normalized joint uncertainty on a shared minimum remains a hypothesis.

For \(p=17,\omega=2\), the two input gauges \(1,4\) have certified radius \(17/5\). Degree-two monomials in the two readings acquire all four labels at grades \((4,1)\) before the independent shell audit. The run paid for 78 pairs of spectral intervals, 110 cross-wrap choices, 78 distinct label tests summed across children and grades, and 34 physical prefix prices. The single univariate degree-two space at gauge one acquired no common label through cap 14. Degree three already succeeds for this small instance. In degree eight at \(p=337,\omega=191\), the two-gauge run at order five acquired no joint signed shell through energy six. [Two-gauge replay](../code/experiments/wide_residue_spectra.py)

## Many gauges with a margin

A bounded-error preparation can use many gauges without enumerating tuples of spectral cells. Suppose a nonnegative discrepancy \(D(x,r)\) is at least one away from the physical label \(r\) or the required grade \(b\), and vanishes on the required fiber. If a trial direction \(f\) has \(\sum(1-\gamma^2D(x,r))|f|^2>0\), its conditional probability of the fiber exceeds \(1-\gamma^{-2}\). For an input span of rank \(s\) with known prefix Grams, prepare the physical leverage distribution with weights \(v^tG^{-1}v/s\). Its probability of that fiber is at least \((1-\gamma^{-2})/s\), by the trace bound on the Gram restricted to the fiber. At \(\gamma=\sqrt2\), at most \(2s\) labels admit such witnesses. Independent samples of order \(s\log(s/\epsilon)\) recover all these labels together with actual graded words, with failure probability at most \(\epsilon\). Perform this on both children and hash the sampled physical words by their computed label and grade. Canonicalize the resulting matched pairs before preparing them coherently. Preprocessing is randomized. Every prepared output is physically verified.

One discrepancy requiring no wrap registers on the physical child trials is
\[
 (q(x)-b)^2+\sum_{j=0}^{\lceil\log_2 p\rceil}
 \left(1-\cos(2\pi\,2^j(E(x)-r)/p)\right).
\]
For a nonzero discrepancy modulo \(p\), repeatedly double its centered absolute fraction until it first reaches \(1/4\). At that step it is in \([1/4,1/2]\), and one summand is at least one. Samples use only the input feature Gram, its prefixes and ordinary physical evaluation. Neither trigonometric sign decisions nor the parameters of a successful fit enter their cost. This margin assumption is stronger than strict positivity of the unscaled signed guard. The eigenvalue construction above can extract a physical word even with arbitrarily small positive signed price on its rational input. [Leverage preparation](PIVOT_LEVERAGE_STATE.md)
