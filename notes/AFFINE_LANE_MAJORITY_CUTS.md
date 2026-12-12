# A physical affine cut from agreements with several unknown functions

Let \(n=mb\) be dyadic, \(Y=X^b\), \(F=\mathbb Q(Y)\), and write an integral physical word as \(\sum_{j<b}X^j f_j\) with \(f_j\in O_F\). The original condition is \(f(\omega)=0\bmod p\), at a prescribed root of order \(2n\). We seek a shortest nonzero word through a cap \(B\). An input family can propose **affine functions with still unknown parameters** on these lanes. Different functions can cover different lanes. An agreement margin gives an exact cut in the original native lattice, with no enumeration of the physical alphabet or parameter values.

A supplier \(v\) gives one affine map per lane, \(L_{vj}:F^{k_v}\to F\). Assume that there is a distribution on instantiated suppliers (maps together with parameter settings) such that, on all but \(h\) lanes of an affordable \(f\),
\[
       \Pr[L_{vj}(a_v)=f_j]\ \ge\ (1+\epsilon)/2 .
\]
The algorithm receives a written map inventory of size \(G\), and budgets \(h,\epsilon\). Many different parameter settings on one supplied map are allowed. More general small-field models that first produce several candidate sets of maps pay for them in \(G\).

## Enumerating the equality patterns

Take \(l\) odd with \(l\ge 2\epsilon^{-2}\log(2b)\). Independent draws from the witnessing distribution have a simultaneous strict majority for \(f_j\) on every good lane with positive probability, by Hoeffding's inequality and the union bound. Enumerate ordered lists of \(l\) suppliers with repetition. For each list give the occurrences **independent** unknown parameters, pooled into \(T=\sum k_v\) field variables.

For every lane and pair of occurrences form the affine equation equating their outputs. Among at most \(b\binom l2\) equations, enumerate the intersections of all subsets of size at most \(T\), including the empty subset. Skip inconsistent systems. Every realized equality pattern is represented: the complete system of equations true at one parameter point has a defining subset of at most \(T\) independent equations. On its common affine flat exactly those tested equalities hold identically. Compute these identities by linear algebra over \(F\). At each lane choose the first member of an equivalence class of size \(>l/2\), and use zero if none exists. This gives an affine function on the entire flat for each lane. At the witnessed point the values on all good lanes are the true ones.

Guess up to \(h\) lane positions and let their values be arbitrary elements of \(F\). The resulting image is an explicit physical affine \(F\)-flat of dimension at most \(T+h\). One branch contains the required \(f\). Pricing the *entire* flat is safe even if other parameter points have additional equalities or different majorities. Every output is checked in the original physical problem. [Hoeffding’s inequality](https://repository.lib.ncsu.edu/bitstreams/d0e6ed15-3e1c-432f-8419-e55ffb6f3171/download)

For exact pricing, expand in a rational basis and intersect with the integral lattice and the original prime equation by integer normal form. An empty intersection costs one test. Otherwise minimize the original positive metric on this affine lattice by exact CVP in integer rank at most \(m(T+h)\); when it contains zero it is a lattice, and the nonzero search uses SVP. Project the center onto the rational direction space and keep its perpendicular cost in the affine case. Rank zero is a direct point check. The cost, including all failures, is bounded by
\[
 G^l\,(1+b l^2)^{O(T+1)}(1+b)^{O(h+1)}
 2^{\operatorname{poly}(m(T+h)+1)}\,\operatorname{poly}(S),
\]
where \(S\) includes the bit sizes of the written field maps, cap and metric and the cost of constructing the inventory is added. One can use fixed-dimensional convex integer feasibility and binary search on integral metric values. Operations on rational flats and integer bases have polynomial bit cost in the written data and dimensions. For polylogarithmic \(m,T,h,l,\log(2+G)\) this gives a quasipolynomial search. A covered global minimum makes the cheapest output globally optimal. The bound does not turn a miss outside this family into a global exclusion.

## Compiling modular Fourier predictions without choosing their amplitudes

At the native prime suppose a supplier predicts \(g_j(\theta)+\sum_{i\le r}c_i\omega^{a_i j}\), with \(\theta=\omega^b\), written \(g\) and unknown \(c_i\in\mathbb F_p\). Allow **even as well as odd frequencies** \(a_i\bmod 2n\). Try the at most \((2n)^r\) possible tuples if they are hidden. Let \(H\) bound \(q(f-g)\) and \(C=(r+1)r^{r/2}\sqrt{mH}\) for \(r\ge1\). Choose a dyadic \(D\mid b\) with \(p>C^{n/D}\). When no useful \(D<b\) satisfies this estimate one may take \(D=b\) and a separate unrestricted parameter for each lane. This fallback can make the cut vacuous. If \(H=0\), take the reference itself.

For \(j=j_0+Dk\) let \(Z=X^D\), \(N=b/D\), and work in \(E=F(Z)\), where \(Z^N=Y\). On the matched lanes of this residue class the reduced correction column is in the span of \(Z^{a_i k}\) evaluated at \(\omega^D\). Guess independent columns of that span and pivot indices for their rank \(t\le r\), omitting determinants zero at the specified prime. For an empty matched subset use \(t=0\) and the reference. The factor \(\omega^{a_i j_0}\) is absorbed into each unknown modular amplitude. Every extra matched row has its augmented minor zero modulo the native prime. At each embedding the minor is bounded by \(C\) by expansion along the correction column and Hadamard on unit-root minors. Since \([E:\mathbb Q]=n/D\), the native prime forces it to vanish over \(E\). This uses the actual bound on the inlier values at the proving step only. [Minor lifting and the odd-frequency support bound](NATIVE_RELATIVE_MODE_AGREEMENT.md)

Let \(\Delta\) be the pivot determinant, and let \(\Delta_i(v)\) replace its \(i\)-th column by the \(t\) **independent formal \(F\)-variables** \(v\) for the pivot corrections. Choose one nonzero coefficient \([\ell]\Delta\) in the \(F\)-basis of powers of \(Z\). Output the following function on every lane in the class:
\[
        L_j(v)=g_j+\frac{[\ell]\bigl(\sum_{i\le t}\Delta_i(v)Z^{a_i k}\bigr)}
                           {[\ell]\Delta}.
\]
The coefficients of this function belong to \(F\), and the function is affine because each \(\Delta_i(v)\) is linear in its replacement column. At the true pivot corrections, the lifted minors give \(\Delta(f_j-g_j)=\sum_i\Delta_i(v)Z^{a_i k}\) on every matched row, including pivot rows. Projection to coefficient \(\ell\) therefore gives exactly the original integral \(f_j\). The other rows may take arbitrary field values. Frequency parity plays no role in this projected identity.

Each proposed list of exponents costs at most \((1+br)^{O(rD)}\) classes of pivot choices across the \(D\) residues, with \(k_v\le rD\) field parameters per resulting map. Field determinants or adjugates compute its coefficients without expanding the permutation sum. Roots of unity and polynomial-size matrices give polynomial bit height in \(n,r\) and the written reference heights. When \(p\asymp2^{n/4}\) and the reference energies and \(B\) are polynomial, \(D=O(1+r\log(2r)+\log(mH+2))\), up to the trivial cap \(b\). A successful modular ensemble therefore gives an exact physical affine cut even when its amplitudes are unknown and the contributing models can change between lanes. The remaining hypothesis is the existence of sufficient agreement with the supplied family.

## Physical check with three unknown translations

At \(n=8,p=577,\omega=27\) take Gaussian lanes and cap six. From the systematic native basis, reduce with exact Gram LLL at parameter \(.75\) and take up to six rows whose energy exceeds the tested cap. This selects three rows, of energies \(9,9,11\), and both signs are tried. The unrestricted LLL basis also contains minima of energy six. The restricted pool tests whether longer references can construct a minimum on their own.

Each supplier is \(g_{vj}+t_v\) with one free Gaussian translation \(t_v\) shared across lanes. For three suppliers an equality at one lane specifies a relative translation. A connected equality graph is determined by choosing two edges and one witnessed difference for each. A disconnected graph giving a majority on all required lanes reduces to a single translated reference there. For every joined pattern, keep one unchosen common translation and permit one arbitrary lane. The first retained lane bounds the common translation by a bounded physical digit; the native congruence gives the lookup for the exceptional digit. For any supplier that matches even once its translation is a Gaussian integer, so this finite implementation also covers field translations.

Across 780 relative translation settings, two of the sixteen shortest words are returned. Neither an individually translated reference with one edit nor an untranslated three-reference majority with one edit finds any. The latter control allows zero at every tie. An independent enumeration of the whole physical ball certifies the minimum and tests the recovered set against the literal majority condition with arbitrary translations. This example was found in a scan of small split primes, and does not establish a general agreement margin. [Exact native replay](../code/experiments/affine_lane_majorities.py)

For odd modular modes, a translated pair of physical lanes can recover a supplier amplitude even when its table has no short integral lift. For even modes, the native linear equation can instead produce an affordable word directly. [Two-lane recovery](TWO_LANE_AMPLITUDE_SEEDS.md) · [Even-mode native equation](EVEN_MODE_NATIVE_CLOSURE.md)
