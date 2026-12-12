# Finding a short path of affine cuts without its order

A native word is an integer vector with \(\sum f_i\omega^i=0\bmod p\). Start from an energy cap \(B\), a bounded interval of possible first integer readings \(t\), and \(N\) integral rows. Every later integer reading \(y_i\) obeys \(y_i=s_i t+c_i\bmod p\). The rows, including the first, span the physical space. Their congruences must hold for every eligible target. At full rank check integrality, the original prime congruence, nonzeroness and the original energy. The [projected direction construction](NATIVE_PROJECTED_DIRECTIONS.md) supplies rows and bounds for both full blocks.

**One-path guarantee.** Suppose some shortest word through \(B\) admits the procedure below in some order. Arbitrarily many steps on its path may append a row whose possible readings are affine functions of the current scalar. At most \(b\) other steps choose one of at most \(K\) parallel lines covering the locally possible reading pairs. A step fixing the old scalar and freeing a new one counts among the \(b\), even with just one line. Then a minimum occurs among the verified outputs of an input-only search in

$$
(2+N(K+1)^3)^{O(b+1)}\operatorname{poly}(S)
$$

bit operations, where \(S\) is the written input size. A single random branch has minimum probability at least \((2+N(K+1)^3)^{-O(b)}\). These bounds depend on one winning path and allow arbitrary sizes on the remaining branches. An unsuccessful budgeted search is inconclusive.

The singleton procedure below strengthens the same bounds to count only cuts with more than one occupied line. In particular an unknown order consisting entirely of one-line cuts, with arbitrarily many changes of active parameter, can be found in polynomial time.

## Computing the local choices

Store the tuple of known readings, including \(t\), as \(X(z)=X_0+zD\) for \(0\le z\le H\) integral. Use \(D\ne0\) when the segment has more than one point. Its tuples satisfy the previous congruences and the real projection energy cap. Initialize with the entire bounded first-reading interval through \(B\). For a fresh row \(i\), form the set \(S_i\) of pairs \((z,y)\) satisfying its congruence and the joint least-real-energy bound. For an independent row the updated energy is

$$
\|x(z)\|^2+(y-a_i\cdot x(z))^2/\|r_i\|^2,
$$

where \(x(z)\) is the old least-norm lift and \(r_i\) is the component of the metric-dual row perpendicular to prior rows. A dependent row gives a linear consistency equation. Thus \(S_i\) is a bounded planar convex quadratic region intersected with an affine lattice. All possible integer wraps enter the test.

Bound \(|y|\le Y\) using the dual row norm and \(B\). Find successive distinct pairs by minimizing the injective integer key \((2Y+1)z+y\), each time imposing a strict lower bound on the previous key. For a normal \(v\) the same method finds distinct attained levels \(v\cdot(z,y)\). Each minimization uses binary search and bounded two-dimensional convex integer feasibility in coordinates for the congruence lattice. The work per query is polynomial in the written bit size. [Bounded convex integer minimization](https://arxiv.org/abs/1006.4661)

1. An empty \(S_i\) closes the branch. When \(S_i\) is contained in a line that is the graph of an affine function of \(z\), append the row for free. This includes a singleton. Two attained points and tests for points strictly to either side of their line decide collinearity.
2. When \(|S_i|\le K\), its individual points are available as paid choices. Otherwise take any \(K+1\) distinct points. In every cover by at most \(K\) parallel lines, two sampled points lie on the same line. Try each primitive normal perpendicular to such a pair and keep a normal exactly when it has at most \(K\) attained levels. Each occupied line gives a paid successor, including vertical lines.
3. When the current segment itself has between two and \(K\) points, allow a paid choice of one of them without adding a row. Continue testing remaining rows after point choices.

The intersection of a chosen line with the congruence lattice is a coset of a line lattice, a singleton or empty. The convex constraints give an integer interval in the line parameter. Reparametrize the retained original tuple by its first point and its step. For nonsingletons the step is a difference of adjacent attained tuples, so its entries and the logarithm of the segment length are bounded by the bit lengths of the original reading ranges. Recompute projection matrices on the original row subsets. This keeps coefficients polynomial in bit length after any number of parameter changes.

At full rank the physical word is rational affine in the last scalar. Integrality and the prime check impose linear congruences. Minimize the physical quadratic on their common progression, checking neighboring points for ties and the excluded zero.

## Why greedy steps preserve a winning order

Exhaust free graph steps before offering paid choices. In the proof, follow an unknown successful reference order. The algorithm's state includes every reference row already processed. Its tuples restricted to those rows lie on the chosen reference segment. Its current scalar maps affinely and injectively to the reference scalar unless the current state is a singleton. Initially the segments coincide. Appending any additional free graph preserves these properties.

For a fresh reference row, the current feasible pairs map into its reference cover because the cap uses at least the reference readings. With a varying current parameter, affine injection preserves parallelism. A reference free graph remains functional or becomes a singleton. For a paid cover we can select the corresponding pullback line, or select the desired pair when at most \(K\) remain. A vertical reference cut fixes the old parameter, so both new segments use the varying new reading. From a singleton, the same possibilities are a vertical progression or individual points. In particular a reference functional step can never create multiple new readings above a fixed old parameter.

If the reference row was already appended, the whole current segment also satisfies the projection cap including that row. Its affine graph in the reference coordinates is either parallel to the reference cover or intersects the cover transversely. In the parallel case it lies on one occupied reference line. In the transverse case at most \(K\) current points are possible. A single transverse line forces a singleton. With multiple lines charge a current-point choice to that reference split. A current singleton can follow the branch containing its already known readings. This proves the induction through all reference rows.

There are at most \(N\) free additions between paid choices and \(O(1+N(K+1)^3)\) paid successors. Exhausting to depth \(b\) proves the time bound. Alternatively choose a uniform power-of-two padded successor at each paid level, retaining the history register. Empty and invalid choices have a failure flag. A successful path uses at most \(b\) choices. This proves the mass bound before a winning order, parameter or offset is known.

## Removing the charge for one-line vertical cuts

On a varying segment, if all feasible pairs for one row lie on a vertical line, every completion has the same old scalar. Fix the entire old tuple to this value and defer the new row. When a functional step leaves a singleton, also apply the following rule.

At a singleton first append any forced single readings. For each remaining row try it as the next scalar by retaining its *entire* feasible ordinate progression. Starting separately from each choice, exhaust functional steps. Every trial still represents all physical completions of the common singleton. An empty trial therefore certifies emptiness. A full-rank trial prices the whole state. If a trial reaches another forced singleton, including by a vertical-only test on its varying scalar, commit its newly fixed coordinates and restart. At least the pivot of that trial has now been fixed. At most \(N\) such commitments occur between branching events.

If all trials stall, form one combined paid menu. Include their row/line successors and small-segment splits. Also include direct choices at the original singleton of any ordinate from a row with at most \(K\) feasible ordinates. This increases the successor count by at most a polynomial factor in \(N\).

For coverage, the common singleton already maps to one point of the hidden segment. A fresh hidden functional step offers at most one ordinate there. If the hidden order next frees a new ordinate, the trial using that exact row keeps its whole progression. A paid nonvertical cover at the fixed old value gives at most \(K\) ordinates and a direct choice suffices. A paid vertical cover allows the matching pivot trial. Previously processed rows at the singleton already have fixed values. In the matching stalled trial the affine-injection argument applies again. A fresh hidden functional step would have been absorbed, and a vertical one-line step on a varying segment would have forced another commitment. A transverse cut on an already processed row still permits a small-segment split. Hence only genuinely multibranch cuts multiply costs along the hidden path. Free restarts and all pivot trials between them cost a polynomial in \(N,K,S\). The padded random branch construction applies to the combined menus.

## Combining strides before branching

For each nonvertical parallel-line cover the primitive step in its congruence difference lattice has a common positive first-coordinate step \(d\). A representative on each occupied line therefore gives at most \(K\) residues of \(z\bmod d\). These are necessary for *every* admissible word, so all successfully acquired covers, even for different rows, can be imposed simultaneously.

Translate by an integer to obtain \(|z|\le T\), \(T\ge1\), translating the acquired lists \(R_i\bmod d_i\) accordingly. Set \(D_0=\operatorname{lcm}_i d_i\). For \(h\ge1\) form the lattice of integer coefficient vectors of polynomials \(F\) of degree at most \(h\) satisfying \(F(r)=0\bmod d_i\) for every listed \(r\in R_i\). These are linear congruences. Find their kernel by integer normal forms and weight coefficient \(j\) by \(T^j\). If its unweighted index is \(I\), the weighted determinant equals \(I T^{h(h+1)/2}\), with \(I\le\prod_i d_i^{|R_i|}\). Overlapping moduli require no factorization.

A nonzero LLL vector of weighted length \(v\) gives \(|F(z)|\le\sqrt{h+1}\,v\) on the range. Test \((h+1)v^2<D_0^2\) in integers. Every surviving \(z\) gives \(D_0\mid F(z)\). A successful test therefore places it among the at most \(h\) integer roots. Factor \(F\) over the rationals and filter its integral roots by range and all acquired lists. Any remaining wrapped fibers still require completion. A sufficient condition from \(3/4\)-LLL is

$$
 \sqrt{h+1}\,2^{h/4}T^{h/2} I^{1/(h+1)}<D_0 .
$$

The polynomial, kernel and root computations take polynomial time in \(h\), the lists and the input size. This replaces the product of list sizes by at most \(h\) scalar candidates on a successful test. A uniformly short path or a uniformly informative collection of these moduli at a true native minimum remains to be proved.

An exact synthetic replay uses 24 rows of a single positive-definite rational quadratic form, with \(p=2^{61}-1\) and \(|z|\le10^{11}\). Each individual projected-energy test has three occupied lines. Their list product has \(3^{24}=282{,}429{,}536{,}481\) terms. The degree-six lattice returned a degree-five annihilator with three bounded integer roots. Checking the original strips retained exactly two labels, and both passed the full quadratic energy test. The fixture was constructed to contain these two labels. Its form is synthetic and supplies no coverage estimate for a cyclotomic input. The script tests the stride and root calculation. The general order search above is a proof using the cited integer-feasibility algorithm. [Exact arithmetic replay](../code/experiments/native_stride_lists.py)
