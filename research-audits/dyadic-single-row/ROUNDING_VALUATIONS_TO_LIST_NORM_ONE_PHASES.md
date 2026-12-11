# Listing norm-one phases by rounding valuations down the dyadic tower

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\ge2\), and let \(U\) be a supplied nonzero fractional ideal. Write
\[
 H_U(v)=\sum_{\mathfrak P}|v_{\mathfrak P}(v)-v_{\mathfrak P}(U)|\log N\mathfrak P .
\]
At any fixed rational \(1<T<\sqrt2\) one can list **every** \(\theta\in K^\times\) satisfying \(\theta\bar\theta=1\) and \(H_U(\theta)\le n\log T\) in \(2^{O_T(\log^2(2n))}\operatorname{poly}(\beta)\) expected quantum time. The input length \(\beta\) includes the basis of \(U\). Each phase gives its real line of preimages by solving \(w=\theta\bar w\) over \(K^+\). No generator of \(U\) or Hermitian value of \(w\) is required.

The polynomial step uses the earlier dyadic projective residue and the filtration evaluation lemma. Rounding the finite valuation centers jointly lets the induction keep the original height allowance at every depth. [Projective quotient and its two residues](../../PROJECTIVE_RATIO_NORM_DESCENT.md) · [Filtration evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration) · [Earlier descent for a prescribed norm](../../DYADIC_NORM_COMPLETION.md)

## One threshold for all finite places

A node is a line \(zE\) in the original \(K\), with \(E\) a standard CM subfield of degree \(d\), \(z\ne0\). Start with \(z=1,\ E=K\). Discard the node if \(z\bar z\notin E\). For a qualifying \(\theta=zb\) one has \(b\in E^\times,\ b\bar b=1/(z\bar z)\). For \(m=[K:E]\) use the center
\[
 t_{\mathfrak q}=\frac1m\sum_{\mathfrak P\mid\mathfrak q}
 f(\mathfrak P/\mathfrak q)(v_{\mathfrak P}(U)-v_{\mathfrak P}(z)).
\]
Only finitely many entries are nonzero. The identities \(\sum ef=m\), \(\log N\mathfrak P=f\log N\mathfrak q\), and the triangle inequality give
\[
 \sum_{\mathfrak q}|v_{\mathfrak q}(b)-t_{\mathfrak q}|\log N\mathfrak q
 \le H_U(\theta)/m\le d\log T .
\]
For \(0\le\rho<1\) round each \(t\) to \(\lfloor t\rfloor+{\boldsymbol1}_{\{t-\lfloor t\rfloor>\rho\}}\), the exponents of an ideal \(C\) of \(E\). At any integer \(v\), distance to \(v\) is affine between the two neighboring integers. Consequently the average over a *common* uniform \(\rho\) of \(|v-v_{\mathfrak q}(C)|\) is exactly \(|v-t_{\mathfrak q}|\). Trying \(\rho=0,1/m,\ldots,(m-1)/m\) gives at least one \(C\) with \(H_C(b)\le d\log T\). Every node recomputes its centers from \(U,z\) in the original field.

## A polynomial for the next quotient

Suppose \(d\ge4\). Write \(\tau(\zeta_{2d})=-\zeta_{2d}\), \(E'=E^\tau\). For a successful rounding put \(a=b/\tau b,\ A=C/(\tau C)\). The exponent errors of \((a)/A\) are the differences of two permutations of the errors of \((b)/C\). Their weighted sum is zero. Thus the integral denominator ideal \(D\) of \((a)/A\) has \(\log ND\le H_C(b)\le d\log T\). In particular \(a\in A D^{-1}\). At the unique dyadic prime of \(E\), \(A\) and \(D\) are units locally. Put \(\pi=1-\zeta_{2d}\). The automorphism \(\tau\) acts trivially modulo two, also on local units. Writing \(b=\pi^v u\) there shows that \(a\) has one of the two local residues \(1,\pi/\tau\pi\bmod2\), since \((\pi/\tau\pi)^2\equiv1\bmod2\). For each case compute a **global lift \(r\in A\)** of the required residue by HNF after clearing odd denominators. Then \(a-r\in2A D^{-1}\) simultaneously at all primes.

Choose a fixed integer \(k\ge1\) with \((k+1)(T^2/2)^k<1\). Compute the coefficient module
\[
                 M=\bigoplus_{j=0}^k(2A)^{-j}(Z-r)^j.
\]
For \(P(Z)=\sum_{j=0}^k p_j Z^j\) in the unshifted monomial basis use the squared norm given by the normalized trace of
\[
 (k+1)\sum_{j=0}^k p_j\bar p_j\,h_a^j,\qquad
                  h_a=\tau(z\bar z)/(z\bar z).
\]
The known \(h_a\in E^+\) is totally positive of norm one, and \(a\bar a=h_a\) on the true branch. At each complex place evaluation at \(a\) has operator norm at most one by Cauchy–Schwarz. The basis translation is triangular of determinant one. Since \(NA=1\) and the geometric mean of \(h_a\) is one, the squared normalized determinant of \(M\) is \((k+1)2^{-k}\). Every \(P\in M\) has \(P(a)\in D^{-k}\).

Compute the first nonzero canonical filtration term of \(M\). Its squared normalized determinant is at most that of \(M\). If evaluation on this term were nonzero, its rank-one image, a subideal of \(D^{-k}\), would have squared normalized determinant at least \((ND)^{-2k/d}\ge T^{-2k}\). Semistability bounds the normalized determinant of the quotient by the kernel from above by that of the term, and evaluation is a contraction on the quotient. The strict contradiction shows that any nonzero polynomial from the term vanishes at every qualifying \(a\) on this trial. Factor it over \(E\). For each linear root of the required archimedean square, solve \(b=a\tau b\) over \(E'\). Its nonzero kernel is one \(E'\)-line, since ratios of two nonzero solutions are fixed by \(\tau\). Carry the resulting physical line, multiplied by \(z\), to the next level.

## Termination, bit cost and number of phases

At \(E=\mathbb Q(i)\) apply the rounding once more. Since \(2\log T<\log2\), all exponents of a qualifying \(b\) equal those of one rounded \(C\). Compute its Gaussian generator and try all four units. Test \(\theta=zb\) in the original norm and height and deduplicate. Height comparison uses integer ideal norms and rational powering.

Choose an integer \(M_0\ge1\) clearing denominators of \(U\). The denominator ideal of any qualifying \(\theta\) has norm at most \(M_0^n T^n\), and its positive integer norm clears \(\theta\). Put \(B_0=(2M_0)^n\). On a true node \(S=\theta E\), some \(1\le q\le B_0\) makes all \(d\) vectors \(q\theta\zeta_{2d}^j\), \(0\le j<d\), integral. They are orthogonal of length \(q\) by the normalized coefficient trace and \(\theta\bar\theta=1\). Hence \(R\cap S\) has covolume at most \(B_0^d\). At every edge recompute this saturated lattice in the original coordinates, discard larger determinants and reselect \(z\) from a reduced basis. The integral Gram determinant bound keeps all refreshed coordinates polynomial in bits, also on false branches. At fixed \(k\), all intervening ideal arithmetic, kernel calculation, polynomial factorization and rational Gram construction have polynomial bit sizes. Use verified quantum factoring with retries for ideals, and the canonical filtration algorithm with recognized failures at fixed ring rank \(k+1\). The tree has at most \(2kn\) children per node and \(\log_2(n/2)\) edges. This pays for all failed branches, and the coverage induction proves the complete expected running-time bound. [Canonical filtration algorithm](ALL_EQUAL_SLOPE_SUBSPACES.md) · [Filtration statement](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L387)

The actual number of phases is polynomial in \(n\) at every fixed \(T<\sqrt2\). Choose a rational \(T<T'<\sqrt2\) and at each node try only one uniform rounding threshold, including at the leaf. Conditional on that node, the expected rounded height of a true continuation is at most \(d\log T\). Markov's inequality gives success probability at least \(p=1-\log T/\log T'>0\) at allowance \(d\log T'\). Use the interpolation degree for \(T'\). The random tree has at most \(4(2k)^{\log_2(n/2)}\) terminal candidates; each true phase occurs with probability at least \(p^{1+\log_2(n/2)}\), by following a successful branch conditionally at each edge. Summing inclusion probabilities proves the cardinality bound. Polynomially many independent trees give bounded-error recovery of the full list, while the exhaustive threshold sweep gives zero error.

## Applying the list to the shortest word

For an arbitrary marked unary lattice take ideal coordinates \(I\) and squared norm \(q(w)=\mathrm{av}(\alpha w\bar w)\), with \(g=\operatorname{covol}(I)^{2/n}\) in that metric. Set \(U=I/\bar I,\ B_w=(w)I^{-1},\ \theta=w/\bar w\). Then \((\theta)/U=B_w/\bar B_w\) and
\[
 \exp(H_U(\theta)/n)\le (NB_w)^{2/n}
       =\operatorname{GM}(\alpha w\bar w)/g .
\]
Thus small geometric mean suffices to recover the real line, without supplying \(w\), its Hermitian value, or any cofactor. Common factors of \(B_w,\bar B_w\) can lower the actual height further. Recovering a real line still requires minimizing on its intersection with the input lattice. The large-geometric-mean branch and that real optimization are handled separately in the fixed-ratio theorem. [Exact unary shortest-vector theorem](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md) · [Trace analysis](../../TRACE_BOUND_EXACT_SVP.md) · [Asymmetric cofactors](../../SLOPE_IDEAL_DESCENT.md)

## Exact relation to the determinant of the real line

Write \(E=K^+\), \(m=n/2\), \(J=(I/w)\cap E\), and \(D=B_w J O_K\). The ideal \(J^{-1}\) is the largest ideal factor of \(B_w\) extended from \(E\), with divisibility compared after extension to \(K\). Indeed \(J=\{a\in E:aB_w\subseteq O_K\}\). At a split pair with exponents \(e_1,e_2\) of \(B_w\), this removes their minimum on both sides. At an inert prime it removes the whole exponent. At the unique ramified prime \(\mathfrak P\) above two it removes the largest even exponent, leaving \(\epsilon=v_{\mathfrak P}(B_w)\bmod2\). Consequently
\[
   ND=2^\epsilon\exp(H_U(\theta)/2),\qquad
   \frac{g(I\cap wE)}{g(O_E)g(I)}
       =2^{\epsilon/m}\exp(H_U(\theta)/n).
\]
Here \(g(O_E)\) uses the unweighted normalized real trace, and the second equality follows from \(I\cap wE=wJ\) and the ideal determinant formula. The orthogonal companion \(iwE\) has the same lattice determinant. The index of \((I\cap wE)+i(I\cap wE)\) in \(I\) is exactly \(g(O_E)^m ND=2^{m-1+\epsilon}\exp(H_U(\theta)/2)\).

One can determine \(\epsilon\) from the ideal and the phase before producing a global word. For a local dyadic generator \(s\) of \(I\) compare \(\theta\bar s/s\) modulo \(\pi^2\), where \(\pi=1-\zeta_{2n}\). Conjugation acts trivially on the local ring modulo \(\pi^2\), since \(\zeta^{-1}\equiv\zeta\bmod\pi^2\). For \(w/s=\pi^e u\) with \(u\) a local unit, the residue is that of \((-\zeta)^e\), and \(-\zeta\) has order two in this quotient. This gives \(e\bmod2\) for every \(n\ge2\). The choices \(I=O_K\), \(w=1\) and \(w=\pi\) exhibit the two factors at height zero. [Real-line determinant and metric normalization](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#the-actual-real-line-and-two-ways-to-find-its-phase)

This identity also quantifies the limitation on using phase lists to solve unrestricted inputs. On a proportion \(1-e^{-\Omega(n)}\) of unitary classes, the known real-cut estimate is \(ND\ge n^{n/4}e^{-O(n)}\) on every \(K^+\)-line. Every norm-one \(\theta\in K\) admits a nonzero solution to \(w=\theta\bar w\), and an integer multiple puts it in \(I\). Thus on those inputs **every** norm-one phase satisfies
\[
             \exp(H_{I/\bar I}(\theta)/n)\ \ge\ \sqrt n\,e^{-O(1)}.
\]
Any fixed height cutoff eventually gives an empty phase list regardless of the physical energy cap. These classes admit polynomial-bit canonical representatives. [Real-cut estimate on all lines](ORTHOGONAL_LINE_LABEL_RANK.md#from-a-field-line-to-an-integral-ideal) · [Class sizes and canonical representatives](../../IDEAL_CLASS_MINIMUM.md)

Even when \(U=R\) a zero-height phase need not carry a minimum. In degree 16 take \(f=1+X-X^3\) and the integral weight \(\alpha=97/(f\bar f)\) on \(I=R\). Relative norms computed by replacing \(a(X^2)+Xb(X^2)\) by \(a^2-Yb^2\) give \(Nf=97\). Evaluation at \(X=51\bmod97\) gives zero, so \((f)=\mathfrak P=(97,X-51)\ne\bar{\mathfrak P}\). The weight is integral since \(\mathfrak P\bar{\mathfrak P}\mid97R\). Division by \(f\) identifies the search with \(f^{-1}R\) in the coefficient metric scaled by 97. Its nonzero cosets modulo \(R\) have centered numerator coordinates \(t\,78^j\bmod97\) for \(0\le j<16\), since \(78=51^{-1}\bmod97\). Rotation gives three orbits of 32 cosets, represented by \(t=1,2,4\). Summing the squares of the representatives in \([-48,48]\) gives \(14550,14065,9409\), respectively. Only the last equals \(97^2\), and centering is unique. Its words of norm one are exactly the 32 signed rotations of \(\bar f/f\), which have distinct nonzero residues. In the zero coset the norm-one words are precisely the signed roots. Hence the original first shell consists of the rotations of \(f\) and \(\bar f\), at grade 97. Every one has \(\exp(H_R(\theta)/16)=97^{1/8}>\sqrt2\). [Larger-degree two-orbit example and scalar recovery](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#a-principal-ideal-on-which-the-value-search-finds-the-minimum)

Degree 16 is the first dyadic degree permitting such a minimum. Positive relative phase height requires unequal exponents at a conjugate pair in the integral cofactor \(B_w\). An odd prime ideal of \(R\) has norm at least \(2n+1\), since its residue field contains a primitive \(2n\)-th root of unity. Thus \(q(w)/g\ge(NB_w)^{2/n}\ge(2n+1)^{2/n}\). For \(n=2,4,8\) the ordinary Hermite constants \(2/\sqrt3,\sqrt2,2\) are strictly below this threshold. Every minimizing word in those degrees has zero relative phase height. Extending the degree-16 input to any higher dyadic degree gives an orthogonal sum of copies in the relative power basis. Each winner occupies one copy, and extension preserves the distinct primes in the supports of \((f)\) and \((\bar f)\), so its phase still has positive relative height. [Nguyen, table of Hermite constants](https://www.di.ens.fr/~pnguyen/Nguyen_HermiteConstant.pdf#page=15)
