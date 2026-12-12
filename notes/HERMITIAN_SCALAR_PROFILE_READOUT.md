# Reading a field line from scalar Hermitian profile histograms

Let \(F=\mathbb Q(Z)\) have dyadic degree \(m\), with \(Z^m=-1\), and set \(S=\mathbb Z[Z]\). Write a physical word in \(k\) slots \(x=(x_0,\ldots,x_{k-1})\in S^k\), of total squared coefficient length at most the integer \(B\ge1\). The original lattice and metric are used at verification. The source is a priced weighted path graph with a nonempty native part. Its normalized native law may have repeated words or nonuniform weights. Let \(E/N\) bound the ratio between foreign and native total path weights before the positive character filter.

The method prices a field-rank-one cut when one Hermitian profile
\[
                    H=x x^\dagger=(x_i\overline{x_j})_{i,j}
\]
has native probability at least \(\tau>0\). The probability may be spread among many different physical words. For any true nonzero profile, \(\operatorname{im}_F H=Fx\) is their common field line. The algorithm recovers all profiles of mass at least \(\tau\) before choosing a word, then intersects each recovered image with the original lattice. Exact SVP in ordinary dimension at most \(m\) suffices to verify and price each resulting cut. At large \(m\), this step is a separate smaller-field call. [Physical single-mark decoder](SINGLE_MARK_NATIVE_RECOVERY.md)

## One scalar polynomial value costs five bounded counters

Write \(x_i=\sum_d x_{i,d}Z^d\). The physical order \(x_{0,0},x_{1,0},\ldots,x_{k-1,0},x_{0,1},\ldots\) is the usual coefficient order in the native ring when \(Z=X^k\). Assume the given transfer can be run in this order. Encode the profile as a polynomial of degree below \(k^2m\):
\[
             P_x(T)=\sum_{i,j,d}[Z^d](x_i\overline{x_j})\,
                                     T^{m(i+kj)+d}.
\]
Each coefficient is an integer of absolute value at most \(B\) by Cauchy–Schwarz, since it is a scalar product of two signed coefficient rotations.

For a nonzero evaluation point \(t\) modulo a small auxiliary prime \(\ell\), set \(A_d=\sum_i t^{mi}x_{i,d}\) and \(B_d=\sum_j t^{mkj}x_{j,d}\). Regarding \(A\) and \(B\) as polynomials in \(Z\) with these coefficients gives
\[
              P_x(t)=\bigl(A(Z)B(Z^{-1})\bmod(Z^m+1)\bigr)\big|_{Z=t}.
\]
The reduction precedes evaluation. At \(d>v\), the two terms of degrees \(d-v\) and \(v-d\) contribute \(A_dB_vt^{d-v}-A_vB_dt^{m+v-d}\). Thus after completing digit block \(d\), add
\[
        A_dB_d + t^d A_d\sum_{v<d}B_vt^{-v}
                -t^{m-d}B_d\sum_{v<d}A_vt^v
\]
to the mark. Track the two current block sums, the two previous weighted sums, and the mark itself. These five counters live in \(\mathbb F_\ell\). Each block update is a written transition in that finite counter state. Its cost is polynomial in \(\ell\), the graph size and the written weight transfer. An additive native character still multiplies the local edge weight. This prices the entire histogram of the quadratic mark with the same positive character filter and interval guarantees as for additive marks, at a factor of at most \(\ell^5\) in the state count.

For polynomial-time list recovery take \(L=\lceil4/\tau\rceil\) and \(\ell>\max(2B,8(k^2m+1)L)\). Record bins of estimated probability at least \(\tau/2\), with per-bin error at most \(\tau/4\). Every true heavy profile contributes its mark at every \(t\ne0\), and there are at most \(L\) listed values per histogram. The interpolation argument uses \(\ell-1\) nonzero evaluation points in place of \(\ell\) field elements. Use degree below \(\ell-1\) after substitution, and the same power series root extraction. This uses \(\operatorname{poly}(k,m,B,1/\tau,1+E/N,\log p)\) work in addition to the charged transfer. Reject out-of-range coefficient tuples, zero matrices, and matrices failing the recorded rank-one test. Failed original-lattice searches on the resulting field lines contribute to the total cost.

An entire scalar orbit by powers of \(Z\) has the same profile. A signed orbit by \(X\) has at most \(k\) profiles because its orientations modulo the \(Z\)-rotations have cardinality \(k\). Consequently any signed orbit of native probability at least \(\beta\) supplies a profile of probability at least \(\beta/k\), including when the source is completely ungated. More generally it suffices to have \(\beta\) mass on any family of at most \(J\) profiles, giving a profile of mass at least \(\beta/J\).

## Reading a majority field line without a common exact profile

Suppose an unknown \(F\)-line carries probability at least \(1/2+\gamma\), with \(0<\gamma\le1/2\), and a panel of small odd rational primes completely splitting in \(F\) is supplied. Use distinct prime ideals \(\mathfrak q\) over these primes, and put \(M=\prod_{\mathfrak q}N\mathfrak q\). At each \(\mathfrak q\) one can price joint histograms of two physical slot evaluations modulo \(\mathfrak q\) using two additive counters of size \(N\mathfrak q\). For robustness, approximate their aggregated ratio-bin probabilities with errors at most \(\gamma/4\), by pricing the joint histogram more accurately when needed. The quotient computation takes place on the terminal bins. It needs no division in the transfer.

Try every pivot slot \(j\). On a correct trial this slot is nonzero on the line, so every inlier has \(x_j\ne0\) over \(F\). Let \(e_{\mathfrak q}\) be the total native probability of inliers with \(x_j=0\bmod\mathfrak q\). The norm bound \(|N_F(x_j)|\le B^{m/2}\) gives
\[
                 \sum_{\mathfrak q} e_{\mathfrak q}\log N\mathfrak q
                         \le \tfrac m2\log B .
\]
For a prime with \(e_{\mathfrak q}<\gamma/2\), the true ratio \(x_i/x_j\) has a unique bin of mass greater than \(1/2+\gamma/2\). Ignore the pairs with zero denominator when forming bins, and measure all bins relative to total native weight. The estimated strict-majority ratio is therefore correct on those primes. At any site with no estimated majority use an arbitrary residue as the report. The product \(J\) of the possibly faulty prime ideals then has \(N(J)\le B^{m/\gamma}\). This bound is valid for each \(i\), and the sites responsible for bad reports need not coincide between trials.

For a fixed \(i\), impose all reported congruences \(u-a_{i,\mathfrak q}v\in\mathfrak q\) on \(S^2\). The resulting rank-two lattice has coefficient covolume \(M\) by the Chinese remainder theorem. For an inlier pair \((x_i,x_j)\) and any nonzero \(g\in J\), the pair \((gx_i,gx_j)\) lies in this lattice. The correct congruences survive multiplication, while the two coefficients vanish at each potentially faulty prime. Minkowski supplies such a \(g\) of squared coefficient norm at most \(mN(J)^{2/m}\), and the coefficient convolution bound gives
\[
             q(gx_i)+q(gx_j)\le m^2 B N(J)^{2/m}.
\]
Use the input bound \(C=m^2 B^{\,1+2\lceil1/\gamma\rceil}\) for this squared radius. If \(M>C^m\), the canonical filtration prefix at normalized determinant \(\sqrt C\) has rank at most one over \(F\). By orthogonal projection of the \(m\) independent scalar rotations of any short vector, this prefix contains its full field line. In particular on the correct pivot trial it contains the pair \((gx_i,gx_j)\), whose ratio is exact over \(F\). Reading every \(i\) gives the original line without guessing the errors or the common scalar. The initial norm bound charges divisibility at each prime once. Replacing these congruences by powers is valid when reports at those powers are priced and the same weighted valuation budget bounds their total faulty log norm. Merely reading first residues does not certify higher powers. [Rank-two projective residue lift](NATIVE_PARAMETRIC_DIRECTION_LIFT.md) · [Combining low-rank congruences](COORDINATE_PROFILE_LIFT.md)

The majority algorithm uses \(k(k-1)\) rank-two module calls and polynomial auxiliary arithmetic in the written panel and the histogram precision. The small primes and their powers must be affordable as counter moduli. The proved condition is on the product of genuine priced congruence indices. Uniform existence of a majority line on arbitrary input remains open.

## List recovery of a field ratio below majority

A binary-form interpolation removes the majority requirement. Suppose some unknown \(F\)-line has native mass at least \(\beta>0\). For a prescribed pair \(i,j\), assume \(x_j\ne0\) on that line and write its exact ratio as \(x_i/x_j\). If both coordinates vanish, their common zero space gives a separate preserving cut. Otherwise one may try both pivot choices. At each auxiliary place read the same joint two-counter histogram as above. Now keep **every** ratio bin with estimated probability at least \(\beta/4\), to error at most \(\beta/8\). Each list has cardinality at most \(L=\lceil8/\beta\rceil\). On all sites where inlier pivot-zero mass is less than \(\beta/2\), the true ratio modulo the site is defined and on the list. The norm bound proves that omitted or inaccurate sites on the true arm have total log norm at most \((m/\beta)\log B\).

Let \(d=2L\), which may be reduced by using the actual maximum listed size in place of \(L\). Let \(D=m(d+1)\). Form the full-rank coefficient lattice \(\Lambda\subset S^{d+1}\) of integral binary forms \(G(U,V)\) of homogeneous degree \(d\) with \(G(a,1)=0\bmod\mathfrak q\) for every listed \(a\) at every site. This uses ordinary integer kernel and HNF with one slack row for each written congruence. Each site contributes index at most \((N\mathfrak q)^L\), so \(\operatorname{covol}\Lambda\le M^L\). By LLL and the Euclidean Minkowski bound there is a computable nonzero coefficient vector \(g\) with
\[
              \|g\|_2 \le 2^{D/2}\sqrt D\, M^{L/D}.
\]
This is a bound on the numerical length. Its logarithm is polynomial in \(D,\log M\), which is the relevant bit cost of HNF, LLL, and factoring.

For any inlier representative \(u=x_i,\ v=x_j\), each good prime divides \(G(u,v)\). Indeed, if \(v\) vanishes there, the true ratio is integral there and therefore \(u\) also vanishes. Homogeneity gives the divisibility even for this imprimitive pair. On the other hand coefficient convolution and Cauchy–Schwarz give
\[
       \|G(u,v)\|_2\le \sqrt{d+1}\,\|g\|_2(mB)^{d/2}.
\]
If the field element is nonzero, then by the absolute norm bound from the power-basis embedding its norm is at most
\[
      M^{L/(d+1)}H^m,\qquad
      H^2=2^D D(d+1)(mB)^d.
\]
This contradicts the good modulus product as soon as
\[
                  M>B^{2\lceil m/\beta\rceil}(H^2)^m.
\]
The inequality involves only written integer products or their certified logarithmic comparisons. A sharper post-LLL test uses the actual squared coefficient norm:
\[
       M^2>B^{2\lceil m/\beta\rceil}
              \bigl[(d+1)\|g\|_2^2(mB)^d\bigr]^m .
\]
Then \(G(u,v)=0\). Over \(F\), factor the nonzero polynomial \(G(T,1)\) and read its at most \(d\) roots in \(F\). Univariate number-field factoring is polynomial in degree and written bit length. The field is given by its degree-\(m\) dyadic equation with coefficients in its power basis. For a root \(\rho\), the exact equation \(x_i=\rho x_j\) supplies a strict field-rank cut, checked by original lattice intersection. Trying all ordered pairs of pivots as needed, one cut in the finite output bank preserves a true inlier. Combining these projected lists directly returns exact lines whenever the product of their sizes is affordable. The next construction avoids this product. Each failed candidate incurs its charged smaller-field cost. [Number-field polynomial factoring](https://ir.cwi.nl/pub/2541)

The modulus condition pays a possibly large number of **small** priced places. The exponent in the LLL length factor does not force an exponential bit cost, because it appears only in the required \(\log M\). Given an affordable sufficient panel, the total work is polynomial in the written panel size, \(m,k,B,1/\beta,1+E/N,\log p\) and the charged transfer costs, apart from pricing the returned cuts. All tests concern the same physical word. This leaves open a proof that every input supplies a heavy field line or some other preserving cut.

## Combining all slot ratios without a product of lists

Choose a pivot \(j\) and \(s>8(k+1)d\) distinct test integers \(t=0,\ldots,s-1\). For each \(t\) read two scalar evaluations of the pair
\[
                 u_t=\sum_{i=0}^{k-1}t^i x_i,\qquad v=x_j .
\]
These mod-\(\mathfrak q\) evaluations are additive marks. Use the previous binary-form algorithm with squared bound \(B_t=B(1+\sum_i t^{2i})\) on the pair, by Cauchy–Schwarz. The bad-site estimate still uses the original pivot bound \(q(x_j)\le B\). A single sufficient panel can be chosen for the largest \(B_t\). Although \(B_t\) itself can be exponential in \(k\), only \(\log B_t=O(\log B+k\log(s+1))\) enters the modulus and bit requirements. The underlying graph remains an original cap-\(B\) graph. All modular edge updates use the known \(t^i\bmod N\mathfrak q\).

Each \(t\) now gives at most \(d\) exact ratios in \(F\). On the correct pivot trial these include the values of \(P(T)=\sum_i(x_i/x_j)T^i\). Interpolate a nonzero \(Q(T,Y)\in F[T,Y]\) with degree in \(Y\) at most \(2d\), degree in \(T\) at most \(s-1-2d(k-1)\), and zero at all listed \((t,Y)\). There are more than \(sd\) coefficients, and its composition with \(P\) vanishes at all \(s\) points with degree less than \(s\). Hence \(Y-P(T)\) divides \(Q\). Factor the bivariate polynomial over the number field and retain the factors giving polynomials \(P\) of degree at most \(k-1\) and \(j\)-th coefficient one. They specify a list of exact field lines. There are at most \(2d\) per pivot.

This interpolation is exact linear algebra over the written number field. Coefficient bit sizes are polynomial in the size of the linear system by clearing denominators and bounding minors. Bivariate number-field factoring has polynomial bit complexity at fixed two variables in the degrees, coefficient bit lengths and field description. The true field line is among the outputs although the finite field ratios and even the errors in their local reports may differ with \(t\). Apart from pricing the final lines the entire construction uses polynomial work in \(k,m,d,\log B_t\) and the priced panel and transfer sizes. [Multivariate factoring over number fields](https://ir.cwi.nl/pub/6598)

## Exact replay on the ungated first shell

At \(n=8,p=881,\omega=767\), use the quartic field \(F=\mathbb Q(X^2)\). The replay takes all 5,504 grade-seven physical paths in their original coefficient order. It prices the 130 nonzero marks modulo 131 by explicitly enumerating those paths, updating the displayed three block-level accumulators and applying a positive finite filter with interval arithmetic. The interpolation sees only the 257 selected bins and uses 500 coefficient columns. It returns two profiles. Their field lines cost 50 rank-four enumeration nodes and yield all 16 shortest words. The separate full-ball check establishes the first grade and verifies that all true words contribute weight \(1/16\) to the native law, while the two profiles each have mass \(1/2\). The reader's trial threshold is \(1/4\). The fixture was already studied, and the shell and field used in the test were chosen for this replay. There is no digit gate or supplied profile in the readout. [Exact experiment](../code/experiments/hermitian_scalar_profile_readout.py)

The below-majority CRT method has a separate readout on the same **ungated** source. For the even-to-odd quartic ratio the histogram reader scans the 44 split places of all rational primes at most 257 that are one modulo eight. The small panel was chosen on this studied input. No actual ratio or pivot value is supplied. There are 88 reported bins from finite interval histograms. The CRT product has 297 bits, and LLL gives a degree-four homogeneous form of squared coefficient length 50. The sharper squared-norm inequality holds at the trial \(\beta=1/2\). Factoring over the quartic field gives three exact candidate ratios. Their saturated original lines cost 55 rank-four enumeration nodes and recover the same independently verified set of 16 minima. [CRT ratio replay](../code/experiments/hermitian_crt_ratio_readout.py)

## Recovering a heavy higher-rank space from projected histograms

Suppose some unknown \(F\)-linear subspace of dimension at most \(r<k\) carries mass at least \(\beta>0\) on the native law of nonzero words through \(B\). Its inliers may be diffuse within the subspace and arbitrary outliers may account for the remaining mass. Given enough affordable split places, a finite bank of exact cuts contains a subspace of rank at most \(r\) that preserves a native word. The construction tries all \(1\le e\le r\) and all size-\(e\) sets of physical pivot slots. It receives neither a gate isolating the inliers nor a point of the subspace.

For existence of a correct trial, start from the promised subspace and move to a proper \(F\)-subspace whenever it carries at least half the mass in the current one. Each move reduces dimension, and rank zero carries no mass because the paths represent nonzero physical words. The final space \(U\) has dimension \(1\le e\le r\), mass \(\sigma\ge\beta/2^r\), and every proper subspace of \(U\) has mass less than \(\sigma/2\). Independent draws of \(e\) words from the original native law therefore have probability at least
\[
                         \rho=(\beta/2^{r+1})^e
\]
of all being in \(U\) and being linearly independent over \(F\). At each of the \(e\) draws the span of the earlier successful draws is proper and removes at most half the mass of \(U\). Choose pivot slots \(I\) on which projection restricts to an isomorphism \(U\to F^e\). The trial bank includes them.

For each probe integer \(t\), query the joint residue histogram on the \(e\) pivots and \(u_t=\sum_{\ell\notin I}t^\ell x_\ell\). This uses \(e+1\) additive counters at a site \(\mathfrak q\) with cardinality \(q=N\mathfrak q\). The auxiliary places are distinct prime ideals of degree one over small odd rational primes completely split in \(F\). Write \(Q_{\max}\) for the maximum charged counter modulus. Obtain a nonnegative rational probability histogram on \((S/\mathfrak q)^{e+1}\) at total variation error at most \(\rho/(16e)\). For example, take a positive native filter with \(\epsilon\le \rho/[64e(1+E/N)]\), then price each of the \(q^{e+1}\) bin masses finely enough for aggregate normalized \(\ell_1\) error at most \(\rho/(32e)\) from the filtered law. Clipping negative numerical estimates and renormalizing can be charged by halving the internal error bound. The coarser target total variation includes both the computed numerical error and the native filter's foreign mixture. A certified lower bound on the filtered root mass controls the normalization, as in the single-mark construction.

Use the **same** rational histogram to form probabilities of \(e\) independent samples. Enumerating the finite product costs \(q^{O(e(e+1))}\) arithmetic operations. In a sample with invertible pivot matrix over \(S/\mathfrak q\), the sampled vectors span one graph \(u_t=\sum_{j\in I}a_j x_j\) over that field. Distinct graphs give disjoint events. The product histogram has total variation error at most \(e\cdot\rho/(16e)=\rho/16\) by the product coupling bound, so this accuracy holds simultaneously for the entire partition into graph outcomes and the singular remainder. Keep every graph with computed probability at least \(\rho/4\). There are at most \(L=\lceil 8/\rho\rceil\) of them. This procedure enumerates projections of actual histogram tuples, without enumerating all possible sets of inliers.

For a true \(F\)-independent inlier tuple, its pivot determinant \(\Delta\) is nonzero. The coefficient convolution bound gives
\[
               q(\Delta)\le S_0=(e!)^2(mB)^e,
               \qquad |N_F(\Delta)|\le S_0^{m/2}.
\]
Here \(q\) in the determinant bound is squared coefficient length. If \(\delta_{\mathfrak q}\) is the native probability of an \(F\)-independent inlier tuple whose pivot determinant vanishes modulo \(\mathfrak q\), summing prime log norms gives
\[
                \sum_{\mathfrak q}\delta_{\mathfrak q}\log N\mathfrak q
                                      \le \tfrac m2\log S_0 .
\]
Call a site faulty when \(\delta_{\mathfrak q}\ge\rho/2\). Their product has norm at most \(J_0=S_0^{\lceil m/\rho\rceil}\). At every other site, independent inlier tuples with invertible pivot reductions have mass at least \(\rho/2\). The existence of such a tuple makes the true graph coefficients integral at that site by solving the pivot system. Every such tuple gives the same reduced graph, so the true graph is listed there. The same good-site set and the same histogram error bound work for all probe integers. At \(e=1\) the determinant is just the single pivot entry, and this argument still applies.

Use one fixed \(F\)-independent inlier tuple only for the height proof. Its pivot determinant is a common denominator \(v=\Delta\) for the row coefficients \(a_j(t)=u_j(t)/v\) over \(F\). Cramer's rule gives \(u_j(t)\) as a determinant with one column replaced by the \(u_t\) values. For \(B_t=B(1+\sum_{\ell\notin I} t^{2\ell})\), a joint squared coefficient bound for the numerator and denominator is
\[
                       C_t=2(e!)^2(mB_t)^e .
\]
Its logarithm is polynomial in \(e,k,\log B,\log(2+t)\). Project each local graph list to its \(j\)-th coefficient and apply binary-form CRT list recovery to that coefficient. At a good site, a fixed global pair \((u_j(t),v)\) can reduce imprimitive. Homogeneity still gives the required divisibility because the true ratio there is integral and listed.

For explicit panel accounting take \(d=2L\), \(D=m(d+1)\), and \(s=8(k+1)d+1\) probe integers \(0,\ldots,s-1\). With \(M=\prod_{\mathfrak q}N\mathfrak q\), \(\widehat C=\max_{0\le t<s}C_t\), and \(H^2=2^D D(d+1)(m\widehat C)^d\), a sufficient check is
\[
                             M>J_0^2(H^2)^m .
\]
All these are integer comparisons. For every \(t,j\) satisfying this trial's common panel check, the coefficient norm and good-product argument gives at most \(d\) exact \(F\)-values including \(a_j(t)\). A failed panel check skips that trial. The hypothesis is that the supplied affordable panel passes the check for a preserving \(e\), or for all \(1\le e\le r\) as a sufficient input-independent choice.

Each true coefficient function is a polynomial \(A_j(T)\in F[T]\) of degree at most \(k-1\), with zero entries on the pivot sites. Apply the bivariate interpolation and factoring above to its \(s\) exact-value lists. This yields at most \(2d\) polynomials per coefficient index. Combine their choices for the \(e\) indices. Each proposed cut imposes \(x_\ell=\sum_{j\in I}[T^\ell]A_j(T)x_j\) for all \(\ell\notin I\). The cut has rank at most \(e\) and is intersected with the original lattice. A correct choice contains \(U\), so all its native inliers remain. No equality is imposed on an original slot based on a residue report alone.

The local histogram and finite product costs are polynomial in the charged transfer size, \(Q_{\max}^{O(e(e+1))}\), the written panel size, and \((1+E/N)e/\rho\). The rational histogram arithmetic, including its \(e\)-fold products, uses polynomial bit length in these parameters and the written source data. HNF, LLL, \(F\)-linear solves, and univariate and bivariate number-field factoring use polynomial bit cost in their written dimensions, degrees, coefficient lengths and \(\log M\). The interpolation systems have only two polynomial variables, with degrees polynomial in \(k,d\). There are at most \(\sum_{e\le r} k^e(2d_e)^e\) candidate subspaces. These costs are quasipolynomial when \(r=\operatorname{polylog}(n)\), \(Q_{\max},\beta^{-1},1+E/N\), and the sufficient panel and transfer sizes are quasipolynomial. The costs of solving the returned smaller-field problems must be included. The result requires an unknown heavy low-rank space, with no condition that nearly all native mass lies in it.

## Constructing a sufficient panel from the input

The split panel can be generated within the stated quasipolynomial budget. Let \(T\) exceed the binary lengths of the integer thresholds for \(M\) in the intended trials. The sufficient bounds above make \(T\) quasipolynomial when their parameters have the stated sizes. Taking \(T\) distinct split primes, with one degree-one place at each, gives \(M\ge2^T\), enough for every such threshold.

For the cost bound, take an odd prime \(a>T+2\) of size \(O(T+1)\). For each nonzero class modulo \(a\), use the Chinese remainder theorem to combine it with \(1\bmod 2m\). All these classes are coprime to \(2ma\) and distinct. Linnik's theorem bounds the first prime in each class by \((2ma)^{O(1)}\), with absolute constants. These are distinct primes splitting completely in \(F\). In particular there are at least \(T\) even after discarding the original rational prime. The algorithm can sieve at increasing doubling bounds and stop as soon as the norm product passes the written threshold. Root enumeration in the selected split primes takes polynomial time in their numerical sizes, which are \((m(T+1))^{O(1)}\). This gives a deterministic construction and keeps the \(Q_{\max}^{O(e(e+1))}\) transfer factors quasipolynomial for polylogarithmic \(e\). The heavy-subspace and leakage conditions remain the coverage assumptions. [Linnik's least-prime bound](https://arxiv.org/abs/0906.2749)

A separate projected-rank test estimates how much native mass can lie in an unknown small field space. When the test certifies enough mass, an enumerated one-prime gate can isolate that space up to small error for covariance recovery. [Rank-mass test and gate construction](NATIVE_RANK_MASS_TEST.md)
