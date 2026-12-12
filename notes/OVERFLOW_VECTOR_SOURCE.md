# Preparing an exact-grade source from fitted physical coefficients

At the first paid rounded overflow, use all bridge, terminal and raw-target charts at a positive exact physical grade \(e\). Within one chart the two children give an actual word \(f=x+y\) and an integer mismatch \(\Delta\). A word is genuine in the chart exactly when \(\Delta=0\). Each genuine word occurs in one chart. The same foreign word can occur more than once when a terminal admits several candidate raw targets. All masses below are on chart addresses, including those repetitions. [Charts and child moments](OVERFLOW_COMMON_KEY_REGRESSION.md)

## Fit the coefficients before asking for the shared label

Write \(z=(f,1)\), and fit an entire vector

\[
       v(f,\Delta)=f+\sum_{j=1}^d \Delta^j A_j z
\]

by least squares on all Cartesian paths of the chart. One paid joint Gram and one nuisance elimination give the matrices \(A_j\). Let \(V=\sum vv^T\) and define a nonnegative proposal weight \(w(f,\Delta)=\|v(f,\Delta)\|_2^2/e\). A genuine word has weight **exactly one**, because it has its original energy \(e\) and every nuisance term vanishes. The total weight on all charts is \(U=\sum_{\mathrm{charts}}\operatorname{tr}V/e\). No matching key, winning chart or genuine count is used in these fits. [Paired Schur certificate](OVERFLOW_SCHUR_CUTS.md)

For a scalar filter \(P(\Delta)\) with \(P(0)=1\), the vector \(P(\Delta)f\) is a feasible fit. Its normalized cost equals \(\sum P(\Delta)^2\) because every Cartesian word has energy \(e\). Thus the vector cost is at most the best scalar cost of the same degree on the same charts. Coordinate-dependent predictions can make the inequality strict.

For prefix weights retain the fitted matrices. A fixed prefix restricts the original graph and contributes a known raw shift and known physical coordinates. Backward tables with the chart's bridge and terminal conditions give all required suffix moments. Translation of the same covariance features gives the exact sum of \(w\) in each prefix. Refit costs are unnecessary. Each moment includes only physical order two and discrepancy order at most \(2d\), with polynomial bit cost in the graph size and the written degree and heights.

Select a chart with probability equal to its root weight divided by \(U\). Then select digits using the actual conditional prefix weights. With ideal amplitudes this prepares \(\sum_v\sqrt{w(v)/U}\,|v\rangle\). Original membership and the physical grade verify the leaf. If there are \(N>0\) genuine words, the verified mass is \(N/U\) and the successful state is uniform. The chart of a genuine word can be recomputed from its path and exact carry and then erased. Approximate rotations need only the priceable prefix ratios. The classical alternative follows only prefixes of weight at least one, of which there are at most \(\lfloor U\rfloor\) at each depth across charts. This gives a target or certifies emptiness when \(U\) is affordable. A budgeted search also charges a large \(U\) as an unresolved arm.

## Price exact prefix counts when the measured foreign weight is small

An additive mismatch with written bound \(H\) permits a common positive modular mask without pricing a product modulus. With \(L\) distinct small primes let \(K(\Delta)\) be the average of their divisibility indicators. Then \(K(0)=1\) and \(K(\Delta)\le \log_2(\max(2,H))/L\) for every nonzero mismatch. A term prices the same weighted Gram with one additional residue counter. Take enough primes for an initial bound \(K\le1/4\) on foreigners. If \(E\) is their total unknown weight, the measured quantity \(D=\sum_v w(v)(1-K(\Delta(v)))\) obeys

\[
                         D\le E\le 4D/3.
\]

If this bound is within the budget, take another prime average with foreign value less than \(1/(4(1+4D/3))\). On every prefix, the marked weight \(\sum wK\) lies between its genuine count and that count plus \(1/4\). Exact counts follow by rounding. The primes and the numerical residue counters have size polynomial in \(1+D\) and \(\log(2+H)\). The same argument applies to a bounded integer mark, scaling the accuracy by its range. This uses a small unnormalized foreign weight even if an exact shell itself has too many words to list. The fit need not have a small residual on every input.

## Read an orbit profile without choosing an orientation

In the ordinary coefficient metric let \(J\) denote signed cyclic shift. On the full grade let \(W\) be the multiplication matrix obtained by summing the chart matrices \(V\), averaging by conjugation with \(J\), and dividing by two. The average commutes with \(J\) and is symmetric, so it is the matrix of a rational element of the real cyclotomic subfield. One signed orbit of a native word \(f\) contributes \(2M_{h}\) to the pre-averaged genuine Gram, where \(h=f\bar f\) and \(M_h\) is multiplication by \(h\). Therefore \(W-M_{\sum h}\) is positive semidefinite. This is domination at **every embedding**. For \(c\) genuine orbits the mean of its eigenvalues is

\[
                           \delta=\operatorname{tr}(W)/n-ce.
\]

The absolute value of any coefficient of this positive slack is at most \(\delta\), by inverse Fourier transform in the negacyclic power basis. If \(0\le\delta<1/2\), rounding the coefficients of \(W\) gives the **exact sum of the profiles** for that orbit count. In particular if the trace allows at most one orbit, the rounded profile is the only possible one on a nonempty grade. With more than one possible orbit the maximum-count sum is conditional on attaining that count, and does not determine the separate profiles.

There is an independent count bound from the same domination. Write \(m=n/2\) and regard \(W\) as an element of the real field. Each genuine \(h\) has real norm at least \(p\), since \(f\) is native and \(N_F(h)=|N_K(f)|\). Hölder across embeddings gives \(c p^{1/m}\le (N_F W)^{1/m}\), with the spectral and trace inequalities also valid when an upper matrix is singular. Either bound below one excludes the grade without choosing any orientation.

## Exact replay

Use degree two at the predeclared overflows for \((n,p,\omega,e)=(8,337,191,6)\) and \((16,641,160,4)\). The vector masses are \(16.191533850\) and \(97.170731707\). The best scalar masses of the same degree are \(31.032141810\) and \(128.224753084\). Exact weighted prefix descent uses 150 and 1,518 prefix queries, plus fitted chart and suffix preparations. The only full words it tests are respectively all 16 and all 96 genuine words. The resulting initial verification probabilities are about \(0.98817\) and \(0.98795\). Independent original membership enumeration runs after the prefix descent and also checks the lower grades.

The first rounded profile is \((6,-2,0,1)\). The second rounding gives the aggregate of the three verified orbits, \((12,0,-2,-2,2,0,1,1)\). Both conclusions come from the matrix computed before any prefix is followed. The finite replay uses exact rational prices and tests the classical descent. Its state mass is computed from those prices. It does not simulate a quantum circuit or require a numerical speedup over the other finite continuations. [Replay](../code/experiments/overflow_vector_source.py)

The unresolved worst-case question is what forces a small \(U/N\), small \(E\), or effective spectral exclusion at a general overflow. There are actual dense empty cubes on which this very source has large mass. For a site used by one block of a disjoint sign cube, its physical row restricts to a single sign. In the cube inequality choose the reference sign in a different block. The retained coefficient of that row is one. Each such coordinate therefore has the full exponential Schur lower bound, even with its own vector nuisance fit. There are exactly \(e\) such sites on this ternary cube, so dividing the trace by \(e\) keeps the same exponential lower bound. Arithmetic range cuts may remove the cube before a refit. [Dense obstruction](SCHUR_DIFFERENCE_CUBE_LIMIT.md) · [Range cuts](OVERFLOW_SHIFTED_RANGE_TILES.md)
