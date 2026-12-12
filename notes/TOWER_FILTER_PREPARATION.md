# Choosing an initial state on a whole tower of physical trials

A successful tag for the balanced representation tree guarantees a decomposition of a true minimum. Preparing a state on the surviving decompositions additionally requires pricing the constraints for that particular tag. The following contraction uses the tag as written, including its individual shifts. It allows local filters at every node and enforces the original prime equation in the root witness test. [Input tag coverage and leaf catalogs](NESTED_SHARED_WINDOW_COVERAGE.md)

## Moment contraction up the tree

Take a binary tree of height \(h\). At each leaf the input supplies a finite catalog of physical words. Different leaf records are independent in the trial domain; their physical support may overlap. A parent word is the sum of its children's words. The trial domain may also carry independent local integer variables in written intervals. For example, to ask if a parent’s left child \(u_v\) lies in a particular modular window, introduce its inside digit \(y_v\in[0,\ell_v-1]\) and a wrap \(w_v\) and write
\[
       d_v=A s_{\mathbb Z}(u_v)+U_v-y_v-pw_v .
\]
Here \(s_{\mathbb Z}\) is any fixed integer lift of the evaluator. Endpoint bounds from the leaf catalogs give a polynomial-bit interval for all required wraps. There is exactly one correct pair \(y_v,w_v\) for each passing left child. A prime equality at the root uses the same formula with a singleton inside digit.

A local scalar reading \(Y_v\) can be any written additive function over the leaf records below \(v\) and its own local variables. Require affine readings on unlisted interval variables. The reading \(d_v\) above is one example; a node may use a fixed number of readings. In particular an ancestor’s coefficients on a leaf may differ from those used at the leaf’s nearer ancestors. At each node take a real polynomial filter \(L_v(\theta_j,Y_v)\), where \(j\) is its depth. Use a common scalar control \(\theta_j\) across that depth. The filters and readings can depend on the node and all of the original input. Independent *written* shifts cost no additional control variables. The amplitude feature on a complete trial \(\xi\) is
\[
                 f_{\theta}(\xi)=\prod_v L_v(\theta_{\mathrm{depth}(v)},Y_v(\xi)).
\]
If the sum of parameter degrees at depth \(j\) is \(d_j\), a tensor grid \(\theta_j=0,\ldots,d_j\) spans **every** real control choice, by interpolation in each parameter. Its size is \(J=\prod_j(d_j+1)\). Linear combinations of the \(J\) features are available too.

Fix two such features and one product of a bounded number of additive scalar tests of bounded total degree. To sum their product on all trials, let \(P\) bound its total degree in all the additive readings, including both complete filters. A subtree keeps the mixed moments of the partial readings of its proper ancestors and the extra tests, weighted by all completed filters inside that subtree. When combining two children, expand each ancestor's power by the binomial theorem on its two partial sums. The filter at the current node consumes the powers of its local reading returned by its children. Local variables enter by an additional product with their own interval power sums. One may request moments with remaining total degree at most \(P\) minus the total degree of the completed internal weights. This ensures that adjoining a filter never requires an unavailable child moment. The root has no outstanding ancestor readings.

There are \(O(h+1)\) open scalars at any node, including a fixed number of outer tests. The tables and convolutions use \((P+2)^{O(h+1)}\) arithmetic operations per node and pair of features, in addition to reading the catalogs. The same contraction works on every decision prefix of the leaf records and local interval variables. Counts have at most the logarithm of the size of the entire trial box in bits. The bit lengths of all expanded polynomial evaluations and power sums are polynomial in \(P+1\), the tree description, and the supplied coefficient bit lengths. Thus for a logarithmic-depth tree, quasipolynomial catalogs, and that degree and height budget, the cost including all \(J^2\) pairs is quasipolynomial when \(\log J\) is polylogarithmic. The cost depends on depth even when there are linearly many nonconstant filters.

## Using the actual shell and the actual intervals

Let \(X\) be the root word. Write \(D_0=s_{\mathbb Z}(X)-pw_0\) for the native equality and \(z_{vi}\) for the difference of the two child digits at site \(i\) of internal node \(v\). On integer trials put
\[
 H_a=1-(\|X\|^2-a)^2-D_0^2-\sum_v d_v^2
                 -\sum_{v,i} z_{vi}^2(z_{vi}^2-1).
\]
The last sum can be omitted if balancing is already imposed or is unnecessary for the requested output. Each of its terms is nonnegative and vanishes exactly for differences in \(\{-1,0,1\}\), the balanced-rounding rule. For integer \(a\ge1\) a positive guard is exactly a valid native trial on the required shell passing all included tests. The guard then equals one. Every other trial has nonpositive guard. A sum of squares of other integral local discrepancies can be included at its individual contraction cost.

Expand the *outer guard alone*. There are \(O((\dim X)^2+\#\text{nodes}\cdot \dim X)\) terms. Each requires at most four additional scalar powers and hence the contraction above prices the full signed Gram
\[
       F_a=\sum_\xi H_a(\xi)\,\phi(\xi)\phi(\xi)^t,\qquad
       \phi=(f_\theta)_{\theta\text{ on the grid}} .
\]
It also prices its prefix Grams. An exact positive direction gives a state fully supported on compatible tower records: at each trial-prefix split, place mass proportional to the positive parts of the two signed child prices. Their sum before clipping equals the positive parent price. At a complete surviving record the guard must be positive. The original word is the sum of the leaf words and can be read reversibly, or recovered by taking one positive branch at each split. Different decompositions may give the same physical word, so the joint state retains its representation register. No probability of guessing an occupied prime residue enters this procedure. [Positive-prefix state and shell selection](RESIDUAL_PENCIL_STATE.md)

The unweighted Gram \(G=\sum\phi\phi^t\) also gives a state before selecting \(a\). Remove dependent columns, write \(h_F=\operatorname{rank}G\), and use prefix masses \(\sum_\xi\phi^t G^{-1}\phi\) normalized by \(h_F\). For the actual set of compatible minimum records, this state achieves at least \(1/h_F\) times the best mass achievable by *any linear combination* of the complete tower filters. This needs neither the set of minimum records nor the controls attaining that best mass. Positivity of the signed Gram or inverse-quasipolynomial best mass on a covering schedule is an additional condition. The tag coverage theorem establishes existence of a passing record; it does not establish either of these concentration conditions.

## Learning exact local filters from the surviving children

There is also a verifiable sufficient condition with no shared controls. Suppose the tests to impose are local additive equalities \(d_v=0\) on the tree, including interval tests encoded with their unique local inside digits and wraps. At a node whose children have already been filtered exactly, try all moduli \(1\le m_v\le M\). Keep the residue-zero branch of \(d_v\bmod m_v\) and compute on that branch the univariate moment matrix
\[
             T_{ij}=\sum_{\mathrm{child\ survivors}} d_v^{2+i+j},
                  \qquad 0\le i,j\le k ,
\]
with local variables included. Compute its kernel and test for a polynomial \(P_v\) with \(P_v(0)=1\). This succeeds exactly when all distinct nonzero attained multiples of \(m_v\) in this branch can be annihilated by a degree-\(k\) polynomial, equivalently when there are at most \(k\) of them. The sum of nonnegative terms \(d_v^2P_v(d_v)^2\) proves the test. Save the indicator \(\mathbf 1_{m_v\mid d_v}P_v(d_v)\). On the domain passing the two child filters this is exactly the zero-test for \(d_v\). Elsewhere at least one child weight is zero. Thus the complete subtree product is its exact indicator. Any successful choice represents the same accepted trials, so later success needs no backtracking over which certified choice was used.

For the residue conditions keep one additional residue state per open ancestor check. Scalar sums combine by modular convolution. For a local interval digit read by several such checks, partition the interval into progressions modulo the least common multiple of their moduli, bounded by \(M^{O(h+1)}\). On each progression ordinary power sums apply. The same treatment applies to bounded digit catalogs by direct evaluation. This adds \(M^{O(h+1)}\) to the multiplicative cost. The polynomial part has total degree \(O(k\cdot\#\text{nodes})\) for the final indicators, including the moment budget needed at a tested node. Coefficients can be chosen from the normalized polynomial with the attained nonzero multiples as roots. They have \(O(k\log(2+\max |d_v|))\) bits up to polynomial factors; the degree-minimal normalized kernel solution finds that polynomial. Global coefficient size therefore stays polynomial in the tree size, \(k+1\), and input bit length.

If every node succeeds, exact counts and rank/unrank of the surviving records follow by the same contraction. Any independent additive bounded energy grades can be carried as extra counters where their ranges are affordable. Further full-word tests can use the outer guard above. This local criterion allows exponentially many distinct residues away from the chosen congruence class and arbitrarily many records even in that class. A uniform input-derived bound on its exceptional multiples, or on the original signed-Gram alternative after it fails, remains open.

## Reading all constraints as one additive target

A different trial encoding extends scalar-sum methods to the overlapping physical tree. Add independent root digit variables \(z_i\in[-\lfloor\sqrt T\rfloor,\lfloor\sqrt T\rfloor]\) and require \(z_i=X_i\). At each internal site use one independent ternary digit and require that it equal the difference of the two child digits. Keep the local inside digits, wraps, and the root native equality. All these discrepancies \(r_j\) are additive functions on the independent leaf catalogs and auxiliary variables. Given an honest complete decomposition, every auxiliary digit is forced. The new trial distribution can have many representations failing these equations.

Bound all \(|r_j|\) by \(U\) and put \(A=\sum_j(2U+3)^j r_j\). Take \(L>\max(T,\max\sum_i z_i^2)\) on the box and define the **signed** integer score
\[
                         S=\sum_i z_i^2+LA .
\]
For any \(1\le a\le T\), equality \(S=a\) first forces \(\sum_i z_i^2=a\) by reduction modulo \(L\). It then forces \(A=0\), and digitwise reduction gives all \(r_j=0\). Conversely every valid trial at energy \(a\) has that score. This is one additive readout for the entire tower. Its values elsewhere can be negative. Its bit length is polynomial in the written tree and the input. On the systematic graph the same construction uses only \(x,e,w\), \(A\) from its linear residuals and \(E=\|x\|^2+\|e\|^2\).

Any exact scalar-sum contraction for this trial set at the named target \(a\) therefore enforces every exterior constraint. One small-prime histogram of \(S\) costs a single additional residue per subtree. For an unlisted interval variable its score contribution is an integer polynomial (degree at most two here). Its residue modulo a prime is fixed on each arithmetic progression of that stride, so the weighted moments on the progression use endpoint power sums. [Acquiring all detectable energy targets](CERTIFIED_SHELL_PREPARATION.md)

A two-level arithmetic replay used deliberately planted leaf catalogs and a window reading. It acquired both filter parameters, obtained a state fully supported on \(2-X\) at energy 5, and checked all fourteen prefix prices against direct enumeration. The two children had nonzero residues 16 and 1 modulo 17. Neither filter level alone passed the signed test. This verifies contraction and preparation conditional on those catalogs; it supplies no estimate of coverage for input-generated catalogs. [Two-level replay](../code/experiments/tower_filter_moments.py)
