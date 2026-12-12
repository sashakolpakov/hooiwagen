# Integer search along a graph segment with shared frequencies

Alexander Kolpakov

Let \(H\) be a positive rational Gram matrix on \(\mathbb Z^N\), \(M:\mathbb Z^N\to\mathbb Z^D\) an integral map, and \(y(u)=(a+Lu)h\) for \(0\le u\le1\), with \(L>0\), rational \(a,L\) and nonzero integral \(h\). We seek the least segment distance \(H[z-y(u)]\) through cap \(B\) among words with \(Mz\ne0\), or a certificate that none qualifies. Assume \(B(H^{-1})_{ii}<1/4\) for every coordinate. Then every qualifying \(z\) equals the coordinatewise rounding of \(y(u)\) for at least one parameter \(u\). In the exact circle compiler \(H\succeq T^2 I/2\), so \(T>\sqrt{8B}\) suffices. When the interval contains an exact phase of a source shortest word and \(B\ge\mu\), minimizing segment distance gives a physical shortest word by the exact real quotient inequality. [Exact graph quotient](EXACT_GRAPH_QUOTIENT_RADIX.md) · [Universal phase interval](ORDINARY_GRAPH_PHASE_INTERVALS.md)

## From a frequency fit to affine lattices

Suppose \(Lh=Cs+e\), where \(C\in\mathbb Z^{N\times k}\), \(|C_{ij}|\le P\), and \(\|e\|_\infty\le E\). First take rational, supplied \(s,e\). Set \(w=\lfloor su\rfloor\in\mathbb Z^k\), \(\theta=su-w\). Every rounded vector is
\[
        Cw+\operatorname{round}(ah+C\theta+eu).
\]
Throughout the whole cube \((\theta,u)\in[0,1]^{k+1}\), the last term changes only on the half-integral level hyperplanes of its \(N\) affine coordinates. Each coordinate varies over length at most \(kP+E\). Enumerate the arrangement of at most \(A=O((N+k+1)(1+kP+E))\) hyperplanes, including the cube boundary. The integer part of \(ah\) contributes only its written bit length. Test a rational relative-interior point of each nonempty face, using \(\operatorname{round}(x)=\lfloor x+1/2\rfloor\) everywhere. Constant affine coordinates use that rule directly. Incremental sign-vector construction intersects each current face with the next hyperplane and its two open half-spaces. Rational linear programming with a common positive slack handles the strict sides and empty faces. The arrangement has \(A^{O(k+1)}\) faces including degenerate intersections; this also pays for all failed refinements.

For each offset \(b\) thus obtained, optimize on the **entire** affine lattice \(b+C\mathbb Z^k\) against the actual segment. Each trial is a physical integer word, and the union contains every word through the cap. Extra offsets or coefficients inconsistent with the face that generated them are harmless because distance and projection are tested on the actual word.

Take an HNF basis of the column image of \(C\) and use its at most \(k\) independent integer coordinates. For \(z\) in this lattice let \(t_z=h^{\mathsf T}Hz/H[h]\). On the three polyhedra \(t_z\le a\), \(a\le t_z\le a+L\), and \(t_z\ge a+L\), respectively, minimize
\[
        H[z-ah],\qquad H[z]-(h^{\mathsf T}Hz)^2/H[h],
                         \qquad H[z-(a+L)h].
\]
All are convex quadratics. Impose the cap in each problem and impose \(Mz\ne0\) by \(2D\) alternatives \(\pm(Mz)_i\ge1\). The interior quadratic may be singular. The segment bound still gives
\(\|z\|_2\le\max(|a|,|a+L|)\|h\|_2+\sqrt{B\|H^{-1}\|}\).
A nonsingular row minor of the image basis therefore bounds every integer coefficient by a number of polynomial written length. Rational bounds and denominator clearing suffice. Bounded quasiconvex integer optimization costs \(2^{O(k\log(2+k))}\operatorname{poly}(\text{input bits})\) per trial, including infeasibility; rank zero needs ordinary substitution. [Hildebrand–Köppe, Theorem 1.1](https://arxiv.org/pdf/1006.4661#page=2)

## Acquiring the fit

If \(s\) consists of \(k\) entries of \(Lh\), enumerate their ordered indices. For each row \(i\), find \(c_i\in[-P,P]^k\cap\mathbb Z^k\) with \(|Lh_i-c_i s|\le E\) by bounded integer linear feasibility. The rows can be chosen independently. Compute and check the residuals exactly.

The frequencies may instead be arbitrary hidden real numbers. Discard dependent columns of a witnessing \(C\), absorbing their real coefficients into \(s\); the retained columns obey the original entry bound. Try every rank \(j\le k\), \(j\) pivot rows, and every nonsingular integral \(j\times j\) matrix \(C_0\) with entries bounded by \(P\). For the true independent columns select a row minor of largest absolute determinant. Every entry of \(c_i C_0^{-1}\) has absolute value at most one by Cramer's rule. With the rational estimate \(\hat s=C_0^{-1}(Lh)_{\rm piv}\),
\[
       |Lh_i-c_i\hat s|
           =|e_i-c_i C_0^{-1}e_{\rm piv}|\le(j+1)E .
\]
Use this tolerance in the independent row searches. The resulting verified rational fit suffices for the segment algorithm even if it differs from the original hidden fit. For rank zero test \(\|Lh\|_\infty\le E\). Exhaustion of all trials without success excludes a hidden fit at the stated \(k,P,E\).

With \(P\ge1\) integral, a bound charging all failed acquisitions and the first successful segment optimization is
\[
 (k+1)(N+1)^k(2P+1)^{k^2}
       \,[\, (N+k+2)(2+kP+(k+1)E)\,]^{O(k+1)}
           2^{O(k\log(2+k))}\operatorname{poly}(\text{input bits}).
\]
The selected-entry version omits the matrix enumeration. In particular bounded \(P\), polynomial \(1+E\), and \(k=O(\log N)\) give strict quasipolynomial bit cost up to the polynomial input factor.

## Two limits on coverage

For typical high-minimum canonical unary inputs, exponentially many distinct words have physical grade at most \(7\mu/4\). The universal interval \([\alpha,\eta]\) of the exact graph construction, prepared at \(B=\mu\), contains an exact phase for one sign of **every** such word. In fact the real minimum lift of \(x\) is \(Sx-(\ell x)h\), with first coordinate \(-\ell x\), so \(|\ell x|\le\sqrt{2G[x]}/T\). The nonzero integral \(Sx\) has \(H[Sx]\ge T^2/2\), and \(\Delta^2(\ell x)^2=H[Sx]-G[x]\). With \(0<\eta\le1\), \(T\ge64\sqrt B/\eta\), \(\Delta=T\sqrt{\rho}\), and \(\alpha=1/(8\lceil\sqrt\rho\rceil)\), these estimates put one sign's exact phase in the interval through \(2B\). Its lift there is a rounded word since \(2B(H^{-1})_{ii}<1/4\). The fit covers every rounded word along the segment, even if its final optimizer uses the smaller cap. [Near-minimum word count](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#exponentially-many-profiles-pass-the-voronoi-relevance-test-below-twice-the-minimum) · [Universal phase interval](ORDINARY_GRAPH_PHASE_INTERVALS.md)

One sheet's projected affine space has dimension at most \(k\). Physical lattice points are separated by \(\sqrt\mu\); those through \(7\mu/4\) fit in a ball in this space of radius at most \(\sqrt{7\mu/4}\), centered at the projection of the origin. Disjoint radius-\(\sqrt\mu/2\) balls show there are at most \((1+2\sqrt{7/4})^k\) such points on a sheet. Thus on these inputs the total number of covering sheets times this factor is exponential in \(D\), even if the interval is partitioned before fitting.

There is a different lower bound for **every input in the compiler's supplied coordinates**. Use the notation of its triangular construction, \(N=D+1\), \(U\ge\max(2,\|G\|,\|G^{-1}\|)\), \(T\ge2^{14}N^2U^5\), and put \(R=T/(4\sqrt U)>2\). The lower triangular matrix approximated by the first \(D\) columns of \(M/T\) has norm at most \(\sqrt U\) and smallest singular value at least \(\sqrt{3/(4U)}\). Its positive diagonal entries have at least this latter size, by reading the inverse diagonal. The primitive kernel has \(h_1=1\), and the unit superdiagonal gives \(h_{i+1}=-\sum_{j\le i}M_{ij}h_j\). Inductively,
\[
 \frac{|h_{i+1}|}{|h_i|}
 \ \ge\ T\sqrt{3/(4U)}-1-\frac{T\sqrt U+1}{R-1}\ \ge\ R .
\]
For the last inequality \(R-1\ge R/2\) bounds the subtracted fraction by \(8U+8\sqrt U/T\). [Triangular graph construction](EXACT_GRAPH_QUOTIENT_RADIX.md#exact-quotient-and-a-rational-margin-in-the-graph-cone)

Let \(H_*=\max(1,k^{k/2}P^k)\) for \(k\ge1\), and \(j_*=\lceil\log_R(2H_*+2)\rceil\). Any \(k+1\) rows of an integral coefficient matrix of width \(k\) have a nontrivial integral dependence with coefficients bounded by \(H_*\): take a minimally dependent subset and its signed rank minors, using a unit coefficient for a zero row. If \(D\ge kj_*\), use rows with indices \(N-kj_*,\ldots,N\) spaced by \(j_*\). The last nonzero term of this dependence applied to \(Lh\) has magnitude at least \(L R^{D-kj_*}\); all earlier terms combined have magnitude at most half the last, by the geometric series. The dependence annihilates \(Cs\) and has residual at most \((k+1)H_*E\). Thus any such fitted interval satisfies
\[
                    L\le 2(k+1)H_*E\,R^{-(D-kj_*)}.
\]
For \(E=0\) this excludes any positive length at the stated rank and coefficient bound. Rank zero directly requires \(L|h_N|\le E\).

At an incumbent \(B\ge\mu\) one has \(B\ge1/U\). For \(D\ge2\), \(\eta\ge64/(T\sqrt U)\) and \(\alpha\le1/(4\sqrt3 R^D)\), since \(\rho\ge3\|h\|_2^2/4\). These inequalities give \(\eta-\alpha\ge R^{-2}\). For \(k=O(\log D)\) and polynomial \(P,1+E\), the fitted length is at most \(R^{-\Omega(D)}\); indeed \(kj_*=O(\log^2 D)\) and \(\log_R(2(k+1)H_*(1+E))=O(\log D)\). Covering the entire universal interval by such fits requires \(R^{\Omega(D)}\) intervals, independent of how their locations, pivots and real frequencies are selected. A segment located using separate information about an actual winner has a different coverage requirement.
