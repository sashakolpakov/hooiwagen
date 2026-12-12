# Searching the single graph-cut price

Alexander Kolpakov

Every rational positive Gram \(G\) has a known integral basis and an obtuse-superbase majorant \(Q=G+v^Tv\) on the same lattice \(L\), with a rational row \(v\). The construction can preserve the energy of a supplied primitive incumbent. This yields a univariate exact optimization problem with a polynomial-time oracle at each argument. [Majorant construction](UNIVERSAL_RANK_ONE_GRAPH_MAJORANT.md) · [Prior prescribed-price and period decoder](../../METRIC_PRICE_CLASSES.md)

## A priced interval algorithm on arbitrary inputs

For nonzero \(v\), write \(vL=\delta\mathbb Z\), with \(\delta>0\) obtained by taking a gcd after clearing denominators. Define
\[
 \phi(t)=\min_{0\ne x\in L}(Q[x]-2t\,vx),\qquad
 F(t)=t^2+\phi(t)=\min_{0\ne x\in L}\{G[x]+(vx-t)^2\}.
\]
Compute \(\phi(t)\) and an attaining word by graph CVP at \(tQ^{-1}v^T\), subtracting the known constant. When zero is an ordinary closest word, a nonzero closest word can be found by pinned minimum cuts on the known obtuse superbase. With \(v=0\) a minimum cut gives a shortest word directly. Every oracle call at a rational argument of polynomial bit length has polynomial bit cost. [Nonzero graph-CVP algorithm](../../METRIC_PRICE_CLASSES.md#the-nonzero-graph-cvp-exception-is-polynomial)

Given an incumbent of cost \(A\), restrict \(t\) to \(\delta\mathbb Z\) with \(0\le t\le\sqrt{A\,vG^{-1}v^T}\) by Cauchy–Schwarz and sign symmetry. A shortest word \(w\) has a representative \(t=|vw|\) there. Then \(F(t)=\mu\), and every attaining word gives grade \(\mu\). Reprice the word at every call in \(G\). For an interval with queried endpoints, \(\phi\) lies above its chord by concavity. Add \(t^2\), minimize the resulting quadratic over the interval's grid by rounding, and discard the interval if it cannot improve the incumbent. Otherwise split it and continue, processing singletons exactly. A returned word remains an inner minimizer on a contiguous interval because its affine function agrees there with a lower envelope. Find the maximal such grid interval by equality tests and two binary searches. On it the chord is exact.

Ordinary midpoint subdivision takes polynomial work per tested node and at most a linear number of nodes in the numerical grid length. Optional maximal-interval tests add logarithmically many oracle calls per tested word. For decision at a cap \(A\), a word through the cap certifies yes. Every remaining interval must be certified strictly above \(A\) for no.

## Exponential interval count for an empty decision at the true scale

On almost all canonical unitary unary inputs, every same-lattice obtuse-superbase majorant given by a rational rank-one row has exponentially many separated low values of \(F\), even in the positive price range for the empty cap \(A=3\mu/4\). This includes majorants acquired from the full Gram with arbitrary excess eigenvalue. The assertion concerns certificates using endpoint chords and allows arbitrary adaptive subdivisions.

Take a class with \(\operatorname{covol}_G(L)=1\) and \(\mu\ge0.999n/(2\pi e)\), as holds with exponentially small exceptions. Set \(\tau^2=vG^{-1}v^T\) for \(v\ne0\), and increase the metric for counting to \(G'=G+8v^Tv/\tau^2\). Its covolume is 3 by the determinant lemma. For \(b=7\mu/4\) the \(G'\)-ball through \(b\) contains \(\exp(\Omega(n))\) lattice words. Indeed the periodic independent-set packing on \(L/2L\) bounds the count including zero below by \(\operatorname{vol}(B_n(\sqrt b/2))/(3\Delta_n)\), since a nonzero vector in \(2L\) has length at least \(2\sqrt\mu\) in \(G'\). The packing exponent makes this bound exponential. Every counted nonzero \(x\) satisfies \(G[x]\le b\), \(|vx|\le\sqrt{b/9}\,\tau\) and \(F(vx)\le b\). The price bound uses \(G[x]\ge(vx)^2/\tau^2\). All these prices have absolute value strictly below the decision search radius. [Typical minimum and periodic packing](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#exponentially-many-profiles-pass-the-voronoi-relevance-test-below-twice-the-minimum)

An interval of width \(6\sqrt\mu\) contains prices of at most polynomially many counted words. Subtract one of them. All resulting words satisfy \(Q[x-y]\le4b+36\mu=43\mu\). Since \(Q\ge G\), the centered \(Q\)-ball through \(\mu/2\) contains only zero; obtuse-superbase ball growth bounds the ball through \(43\mu\) by \(n^{O(1)}\). After sign symmetry and keeping one parity of \(vx/\delta\), we can therefore select exponentially many positive prices with spacing at least \(3\sqrt\mu\) and \(F(t)\le b\). The counted words need not themselves solve the oracle query. [Graph ball growth, equation (3)](../../MIDPOINT_FACET_SEARCH.md)

Any chord over an interval containing two selected prices \(t_1,t_2\) lies below \(\phi\) at both. At the midpoint, an actual grid value by parity, the chord plus the squared argument is at most
\[
          (F(t_1)+F(t_2))/2-(t_1-t_2)^2/4
                         \le (7/4-9/4)\mu<0 .
\]
Such an interval cannot certify the empty positive cap. A cover by valid chord-certified intervals or singleton evaluations has exponential size, even if entire affine contact intervals can be computed at unit cost. At each selected price any nonzero graph-CVP response \(x\) satisfies \(|vx-t|\le\sqrt{b-\mu}\). The disjoint response windows give exponentially many different slopes \(-2vx\) in the actual oracle. The lower envelope is locally finite because \(Q\) is positive definite; at a tie either adjacent active slope can be used. Thus an explicit sweep through all affine pieces is exponential as well.

The intervals and prices here are in the scalar parameter of the exact graph oracle. These bounds permit a winning price to be found early by a different selection rule. They do not bound a computation that processes the oracle or the original Gram by other means.

## Strict local minima at the true energy scale

Suppose the physical grades have spacing at least \(1/M\), with \(M\) polynomial in \(n\), and \(\mu=O(n)\). Start at a counted word \(w\), with \(t=vw\) and \(G[w]\le b\). If \(w\) does not solve the inner problem, move to an optimizer \(x\). If it solves it and another optimizer has a different reading, move to that optimizer. In either case
\[
                 G[x]+(vx-vw)^2\le G[w],\qquad G[x]<G[w].
\]
Reset \(t=vx\) and repeat. There are at most \(M(b-\mu)\) changes. Their squared price differences sum to at most \(b-\mu\), so total price displacement is at most \(\sqrt M(b-\mu)\). At termination every optimizing word at \(t\) has reading \(t\). Local finiteness gives \(F(t+h)=F(t)+h^2\) for all sufficiently small \(h\).

To check ties use two graph calls at rational \(t\pm\eta\). Values \(Q[x]-2t\,vx\) lie on a rational grid with known denominator \(D_0\). For \(|h|\le1\), comparing against the current word and using \(Q[x]-2(t+h)vx\ge Q[x]/2-2(|t|+1)^2vQ^{-1}v^T\) gives a polynomial-bit bound \(U\) on the absolute readings of all optimizers at \(t+h\). Choose \(0<\eta<1/[4D_0(U+1)]\). The two calls select opposite reading extremes among the optimizers at \(t\). This gives an exact step for moving to a strict local minimum.

Thin the separated starting prices to spacing greater than \(2\sqrt M(b-\mu)+3\sqrt\mu\), losing at most a polynomial factor. The terminal minima are distinct. They can be taken inside the positive price interval for \(A=3\mu/4\). The starts lie at most \(\sqrt{b/9}\,\tau\), and this range has exponential length by the separation count. The polynomial displacement fits in the remaining margin. Discarding starts within polynomial distance of zero costs only polynomially many. The terminal values are at most \(b\).

## Exponentially many strict local minima are nonglobal on nearby inputs

A polynomial-bit perturbation preserving the mark gives inputs for which exponentially many of these strict local minima are nonglobal, for every same-lattice rank-one graph majorant of the perturbed input. Let \(G_0\) be a typical canonical unary input from the factor-count theorem. For \(1\le j<n/2\) write \(c_j(x)=\langle x,J^jx\rangle_{G_0}\). These integers and \(G_0[x]\) determine the physical profile \(x\bar x\) by the real cyclotomic power basis. On the original shortest shell \(|c_j|\le\mu_0\le n\). Choose independent uniform integers \(a_j\) in \([1,8n^2]\), let \(M=16n^7\), and take
\[
                   G[x]=G_0[x]+M^{-1}\sum_j a_j c_j(x).
\]
This form is \(J\)-invariant and \(M G\) has integral grades. By Cauchy–Schwarz the relative change in every squared length is at most \(1/n^4\). The original integer grade gap forces every \(G\)-shortest word to be \(G_0\)-shortest for large \(n\). The new covolume is \(1+o(1)\). Use the original typical minimum bound with \(0.9995\) in place of \(0.999\) to obtain the required \(0.999 n/(2\pi e)\) after perturbation. Clearing the common Gram denominator, if required, changes all energies by one common scale.

The weights isolate one minimizing profile with probability at least \(1/2\). Condition on all weights except \(a_j\) and consider the lower envelope over the original minimizing profiles. Its slopes are integers in \([-n,n]\), so ties between different \(j\)th coefficients can occur at at most \(2n\) weights. Distinct profiles that remain tied differ in some coefficient. A union bound over \(j<n/2\) proves the claim. Choosing the perturbation requires no shortest-shell enumeration. On the isolation event the total number of physical global minima is at most \(2n\,2^{O(n/\log n)}=e^{o(n)}\) by the typical multiplicity bound. [Supplied-profile allocation and multiplicity](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#decision-and-reconstruction-at-a-supplied-profile)

Each global price satisfies \(F(t)=\mu\) and is the reading of a physical minimizer. At most \(e^{o(n)}\) of the exponentially many distinct strict local minima can therefore be global. The perturbation is a polynomial-time randomized choice on each typical base. Its output has a valid invariant metric and may lose canonical unimodularity. Convergence to a strict local minimum of the exact graph oracle is insufficient to guarantee a shortest word. A different global selection rule remains open.

The isolation can be made deterministic with polynomial input bit length. Use the weights \((4n+1)^j\). The largest differing coefficient on two original shortest profiles dominates the contribution of all smaller indices, since the differences have absolute value at most \(2n\). Divide the weighted sum by an integer larger than \(2^{10n}\sum_j(4n+1)^j\), giving relative error \(\varepsilon\le2^{-10n}\) with \(O(n\log n)\) denominator bits. The preceding shell preservation and counting arguments still hold. The number of descent steps need no longer be polynomial, but their total price displacement remains \(O(n)\), as follows.

All words visited have old grade at most \(2\mu_0\) for large \(n\). Their old integer grades cannot increase, since the new grade decreases and \(4\mu_0\varepsilon<1\). There are \(O(n)\) steps crossing old grades, whose total absolute displacement is \(O(n)\) by Cauchy–Schwarz and the squared displacement budget \(b-\mu\). Within each old grade \(s\), the new energy decreases through an interval of width \(2s\varepsilon\); those squared displacements sum over all old grades to \(O(n^2\varepsilon)\). Strict descent visits distinct words. Packing disjoint balls of radius \(\sqrt{\mu_0}/2\) around the visited words inside an enlarged old-metric ball bounds their total count by \((1+2\sqrt2)^n<5^n\). Their total same-grade displacement is at most \(O(n\sqrt{5^n\varepsilon})=o(1)\). Polynomial spacing of the start prices therefore still yields exponentially many distinct terminal prices. This gives a deterministic map on each typical base, and the strict minima obtained are minima of the continuous \(F\) at valid grid prices. Their neighboring grid points need not lie in the open interval of strict local minimality. Discrete parity and bit-cost statements throughout use the rational price row supplied by the construction.
