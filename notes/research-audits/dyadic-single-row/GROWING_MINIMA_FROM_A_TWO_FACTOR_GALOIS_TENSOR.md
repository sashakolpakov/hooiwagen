# Recovering a growing unary minimum from two Galois factors

Alexander Kolpakov

There are weighted principal ideals of every sufficiently large dyadic degree \(n\) for which a single homogeneous unary list on \(L\otimes_R\tau L\) recovers and certifies the entire first shell of \(L\). Their squared minimum divided by their squared determinant scale grows as \(\Theta(n^{1/4}/\log n)\). The algorithm takes the marked Gram presentation alone. The construction assigns large weights at isolated real embeddings and reciprocal weights at their neighbors. This makes the two-factor product affordable even when the source profile has a large tail after any \(O(\log n)\) scalar lags. The spike construction is inspired by the many-factor example in Socratic dialogue round 291.

## A test on the input

Let \(K=\mathbf Q(\zeta_{2n})\), \(R=\mathbf Z[\zeta_{2n}]\), and write \(L\) in any field chart as a fractional ideal \(I\) with \(q(x)=\operatorname{av}_K(\alpha x\bar x)\), where \(\alpha\in K^+\) is totally positive. A rational chart and \(\alpha\) follow by linear algebra from a marked Gram. Write \(g(L)=\operatorname{GM}_K(\alpha)(NI)^{2/n}\). Take \(\tau(\zeta)=\zeta^5\). Form the unary ideal \(J=I\,\tau I\) with weight \(\alpha\,\tau\alpha\), and use the complete homogeneous list through squared grade \(5g(J)/2\). Here \(g(J)=g(L)^2\). The radius above determinant scale matters. For every \(0\ne Y\in J\), AM–GM already gives \(q_J(Y)\ge g(J)\). [Complete homogeneous unary ball](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

For every nonzero listed \(Y\), solve \(\tau^2 b=(\tau Y/Y)b\) by rational linear algebra. A nonzero solution space is \(b_0 E\), with \(E=\operatorname{Fix}(\tau^2)\) of degree at most four. For the genuine \(Y=x\,\tau x\), this section contains \(x\). Intersect it with the original \(I\) by integer normal form and solve SVP with the inherited physical metric. Each of these final SVP calls has ordinary dimension at most four. A false \(Y\) can still contribute a verified word. The total cost, including all sections and returned words, is bounded-error expected quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\), where \(\beta\) counts the original presentation. Field arithmetic, the section bases, and the rational quadratic forms have polynomial written height. The construction commutes with any scalar recharting \(x\mapsto c x\), under which \(Y\) becomes \(c\,\tau c\,Y\). [Twisted tensor readout](GALOIS_TENSOR_READOUT_WITHOUT_NORM_ALLOCATIONS.md)

There is a deterministic check on any returned word \(x\) which certifies both first shells. Test \(xR=I\) by HNF. Put
\[
 A=q(x),\qquad l=\min_\sigma \sigma(\alpha x\bar x),\qquad
 \eta=\max_{1\le j<n}|\langle x,\zeta^jx\rangle_q|.
\]
If \(\eta\le l/8\), the first shell of \(I\) consists of the \(2n\) signed powers of \(\zeta\) times \(x\), at grade \(A\). The minimum of \(\pi I\), \(\pi=1-\zeta\), is \(2(A-\eta)\). Its full first shell consists of the two-site signed words \(x(\pm\zeta^a\pm\zeta^b)\), \(0\le a<b<n\), at this grade. These tests and the extraction of the ties have deterministic polynomial bit cost. The test on \(l\) is just nonnegativity of \(\alpha x\bar x-8\eta\) at the real embeddings.

Indeed, for \(v=\sum v_i\zeta^i\in R\) and integer \(k=\sum v_i^2\), the Gram in this basis has diagonal \(A\) and other entries of absolute value at most \(\eta\). Since \(\sum |v_i|\le k\),
\[
                 q(xv)\ \ge\ \max\{lk,\ k[A-\eta(k-1)]\}.                 \tag{1}
\]
For \(k>2A/l\) the first term exceeds \(2A\). For \(3\le k\le2A/l\) the second term is at least \(3kA/4>2A\). At \(k=2\) the least value is exactly \(2(A-\eta)>A\), attained with the cheaper sign of a maximal lag. These two-site words belong to \(\pi R\), since \(R/\pi R=\mathbf F_2\). At \(k=1\) every word is a signed root and none belongs to \(\pi R\). This proves the test. If no generator passes, the finite search still supplies its verified physical candidates.

## A rational family at growing normalized grade

Set \(b=\log_2 n\), \(d=n/2\). The \(d\) real embeddings form one cyclic orbit under \(\tau\). For all sufficiently large \(b\) use the dyadic numbers
\[
 H=2^{\lfloor b/4\rfloor-10},\qquad
 \delta=2^{-\lceil\log_2(32(b+1))\rceil}.
\]
Independently mark each site with probability \(\delta\). A peak is a marked site having two unmarked neighbors on this orbit. Set \(a_i=H\) at peaks, \(a_i=H^{-1}\) at their neighboring sites, and \(a_i=1\) elsewhere. If there are \(p_*\) peaks, there are between \(p_*\) and \(2p_*\) low sites. Every adjacent product \(a_i a_{i+1}\) is at most one.

With probability tending to one, \(p_*/d\) lies in \([\delta/2,2\delta]\). The expected peak count is \(d\delta(1-\delta)^2\). Peak indicators at cyclic distance greater than two are independent, so the variance of their sum is \(O(d)\). Chebyshev suffices since \(d\delta^2\to\infty\). On this event the mean of the \(a_i\) is \(\Theta(\delta H)\) and their geometric mean lies between \(H^{-2\delta}\) and one.

For the nonconstant power-basis lags let \(c_{ij}=\operatorname{Re}\sigma_i(\zeta^j)\), with one embedding per conjugate pair. Each \(a_i\) has the same expectation, and \(\sum_i c_{ij}=0\) for \(1\le j<n\). Variables \(a_i\) at mutual cyclic distance greater than four depend on disjoint input coins. Color the cycle's distance-four graph with at most nine colors. On each color the centered variables \((a_i-\mathbf E a_i)c_{ij}\) are independent, bounded by \(H\) in absolute value, and have variance at most \(3\delta H^2\) each, since only a peak or one of its two neighbors changes \(a_i\) from one. Scalar Bernstein on each color with \(u=4\log(2n)\), followed by a union bound on colors and lags, gives probability \(1-O(n^{-3})\) for
\[
 \max_{1\le j<n}\left|d^{-1}\sum_i a_i c_{ij}\right|
 \ \le\ 9H\left(\sqrt{6\delta u/d}+\frac{2u}{3d}\right)
 \ \le\ (128H)^{-1}.
                                                                    \tag{2}
\]
The last inequality holds for sufficiently large \(n\) by the explicit choices of \(H,\delta\). [Scalar Bernstein inequality](https://academic.oup.com/book/26549/chapter-abstract/195070651)

Use \(I=R\). To obtain a written rational Gram, approximate the sampled vector by the embeddings of an element \(\alpha\in K^+\) within \(1/(128H)\) at every site. In the orthogonal real power basis \(1,\zeta^j+\zeta^{-j}\) for \(1\le j<d\), the exact expansion of the real vector has scalar coefficient its mean and coefficient \(d^{-1}\sum_i a_i c_{ij}\) on the \(j\)th pair. Certified approximations to the roots of unity and dyadic rounding to coefficient error at most \(1/(512Hn)\) suffice since each basis element has house at most two. This takes polynomial bit time. The Gram entries are then exactly rational traces. One can reject and redraw after testing the peak count and \(\eta\le 1/(32H)\) on the rounded coefficients. Equation (2) and the approximation ensure a good draw passes, so the family is generated in expected classical polynomial bit time.

Write \(\epsilon=1/128\). The approximation gives \((1-\epsilon)a_i\le\alpha_i\le(1+\epsilon)a_i\). On every accepted draw \(l\ge(1-\epsilon)/H\) and \(\eta\le l/8\). The generator test therefore proves
\[
 \frac{\mu(L)}{g(L)}
   =\Theta(\delta H)
   =\Theta\!\left(\frac{n^{1/4}}{\log n}\right),\qquad
 \frac{\mu(L)}{\mu(\pi L)}
   =\frac{A}{2(A-\eta)}\longrightarrow\frac12 .
\]
For the actual first word \(x=1\), its two-factor tensor \(Y=1\) obeys
\[
      \frac{q_J(Y)}{g(J)}
      =\frac{\operatorname{av}_i(\alpha_i\alpha_{i+1})}
             {\operatorname{GM}(\alpha)^2}
      \le \left(\frac{1+\epsilon}{1-\epsilon}\right)^2 H^{4\delta}
      <\frac52 .
\]
Thus a successful homogeneous tensor list acquires an attaining section on every accepted instance, including after arbitrary isometric changes of presentation. In that section a shortest word must be one of the signed roots times the transported generator. The exact test then certifies the full result. On this family repeating independent trials until that certificate appears gives a zero-error expected quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) optimizer. On arbitrary inputs a fixed number of attempts retains the same time bound and can return that a certificate was not found.

For comparison with a scalar lag search, a fraction \(\gg\delta\) of the sites are peaks and at least half have nominal weight one. The pairwise variance identity gives \(\operatorname{Var}(\alpha)\gg\delta H^2\). Orthogonality of the real power basis shows that removing the mean and any \(k\) pairs removes at most \(2k\eta^2\) from this variance. For \(k=O(\log n)\) the residual RMS length grows as \(\Omega(H\sqrt\delta)\), while \(\operatorname{GM}\alpha\) remains between absolute constants. This separation also holds on sufficiently accurate fixed-pole compilations. There the centered profile of a true first word is the squared magnitude of the scalar compiler times the original unweighted profile. Divided by the common squared scale it approximates \(\alpha\) with arbitrarily small relative error. The explicit compiler margin preserves the original grade, and projecting onto the complement of the lag span can only decrease the norm of this perturbation. [Fixed-pole compiler](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md) · [Scalar profile tubes](INTEGRAL_PROFILE_TUBES_AT_THE_FIXED_AFFINE_POLE.md)

The example uses nonconstant metrics on a principal ideal. For a canonical unitary ideal the metric is fixed and the ordinary class can carry the difficulty. The bound above gives a growing-minimum family for the twisted tensor search. Coverage for arbitrary canonical unitary classes remains open.
