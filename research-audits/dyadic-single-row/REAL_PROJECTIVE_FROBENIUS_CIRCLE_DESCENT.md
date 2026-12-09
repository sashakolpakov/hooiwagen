# Real half-field descent through the endpoint two

Alexander Kolpakov

Let \(F=\mathbb Q(\zeta_{4d})^+\) have dyadic degree \(d\), and let \(P\) be a rank-two projective \(O_F\)-module with a positive binary quadratic form at every real embedding and the normalized trace metric. Write \(g(A)=\operatorname{covol}(A)^{2/\operatorname{rank}_{\mathbb Z}A}\) in the stated metric. Given the module and metric, for every fixed
\[
                       c<2\cdot3^{4/27}
\]
one can list every \(F\)-line \(W\) with \(g(P\cap W)\le c\,g(P)\) in expected quantum time \(2^{O_c(\log^2(2d))}\operatorname{poly}(\beta)\). The input length \(\beta\) includes all rational field and metric coordinates. The case \(c=2\) already works with forms of bidegree \((24,24)\). A fixed longer sequence of conjugates gives any fixed \(c<2\cdot3^{8/27}\).

For a real unary ideal \(I\) with invariant positive metric, put \(g^*(I)=g(I)/g(O_E)\), where \(E\) is its real dyadic field and the ring uses the unweighted normalized trace. The theorem gives the whole nonzero ball \(q(x)\le c\,g^*(I)\) in the same quasipolynomial time, including at \(c=2\). The metric may be nonconstant and the ideal may be nonprincipal. The earlier circle calculation gave this conclusion for fixed \(c<2\). Here two conjugate directions satisfy a homogeneous cubic congruence at three. A second prime reads their common projective direction. [Real-circle metric and tower normalization](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#real-binary-forms-in-the-inherited-metric) · [Frobenius interpolation for norm-one phases](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md)

## The integral module of forms

For \(d=1\) ordinary planar reduction suffices. Otherwise take \(K=\mathbb Q(\zeta_{4d})\) over \(F\), \(P_K=P O_K\), and \(\sigma(\zeta)=\zeta^3\). Use any rational \(F\)-basis of the input space to write \(\sigma P\) and its conjugated metric. Extension preserves the ratio of the line and ambient scales. Indeed \(g(O_K)=1\) in normalized coefficient trace, the determinant-ideal and metric norms both square on extension, and the base degree doubles. Thus \(g(P_K)=g(P)/g(O_F)\), and the same formula holds for a real saturated line. Flatness gives \((P\cap W)O_K=P_K\cap KW\).

Let \(k\) be fixed, \(N=(k+1)^2\), and start with
\[
 M_0=\operatorname{Sym}^k(P_K^\vee)\otimes_{O_K}
                     \operatorname{Sym}^k((\sigma P_K)^\vee),
\]
where the duals are algebraic \(O_K\)-duals. At every complex embedding use \(N\) times the average of \(|p|^2\) on the product of the two real metric unit circles. Each point evaluation on these unit circles is a contraction. On each factor the \(k+1\) forms \((X+iY)^j(X-iY)^{k-j}\) in real orthonormal coordinates are distinct orthonormal frequencies before the factor \(k+1\). The determinant of their change from monomials has modulus \(2^{k(k+1)/2}\). The tensor metric therefore gives
\[
                  g(M_0)=N\,2^{-2k}g(P_K)^{-2k}.                     \tag{1}
\]
This uses the same scale for \(\sigma P_K\) and \(P_K\). Exact rational circle moments computed from the paired inverse metric entries give the required ordinary Gram matrix. [One-circle determinant and exact moments](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#real-binary-forms-in-the-inherited-metric)

Three is inert in \(F\). Its Frobenius is \(\sigma|_F\), since \(3\) has order \(d\) modulo sign in \((\mathbb Z/4d)^\times\). At the prime of \(F\) above three choose a local basis of \(P\) and its \(\sigma\)-image for \(\sigma P\). Denote the dual coordinates by \(X,Y\) and \(U,V\), respectively. The same bases work above every prime of \(K\) over three. For \(0\le i,j\le k\) put
\[
  h_{ij}=\min(\lfloor i/3\rfloor,k-j),\qquad S_k=\sum_{i,j}h_{ij},
  \qquad\Delta=X^3V-Y^3U .
\]
Replace the ordinary biform basis at those primes by
\[
 X^{i-3h_{ij}}Y^{k-i}U^jV^{k-j-h_{ij}}(\Delta/3)^{h_{ij}} .
                                                                    \tag{2}
\]
Keep \(M_0\) at all other primes. The basis change is triangular in the first \(X\)-exponent with diagonal \(3^{-h_{ij}}\). Clearing these column denominators gives an integral unipotent change. The resulting module \(M\) is between \(M_0\) and \(3^{-\lfloor k/3\rfloor}M_0\), and
\[
                  g(M)=N\,2^{-2k}3^{-2S_k/N}g(P_K)^{-2k}.            \tag{3}
\]
One obtains the local basis by reduction of generators in \(P/3P\). The finite quotient between the two displayed bounds permits HNF assembly from the local data. No global free basis of \(P\) is needed.

To check the evaluation ideal, take any nonzero \(w\in P\) and let \(\mathfrak a\) be its content, the ideal of all algebraic dual readings. At three divide \(w\) by a local generator of \(\mathfrak a\). For the resulting primitive coordinates \(x,y\), the next coordinates are \(\sigma x,\sigma y\), with \(\sigma x\equiv x^3,\ \sigma y\equiv y^3\pmod3\). Thus every copy of \(\Delta/3\) in (2) evaluates integrally. Bihomogeneity restores the full ideal bound
\[
              p(w,\sigma w)\in
             \big(\mathfrak a\,\sigma\mathfrak a\big)^k O_K
                       \qquad(p\in M).                               \tag{4}
\]
Away from three this follows directly from the duals. Thus a word of nonprimitive content at three obeys the same intrinsic line test.

## Annihilation and recovery of a projective residue

Let \(S=P\cap Fw=\mathfrak a^{-1}w\). At each embedding, evaluation has norm at most the product of the two metric lengths to power \(k\). The geometric mean of the squared evaluation norms is bounded by \(\operatorname{GM}(H(w))^{2k}\), with \(H(w)\) the local squared length. The lower scale of a nonzero image ideal in (4) is \(N_F(\mathfrak a)^{4k/d}\), and \(g(S_K)=\operatorname{GM}(H(w))N_F(\mathfrak a)^{-2/d}\). By (3), the first canonical filtration term of \(M\) vanishes at every sought pair as soon as
\[
                   N\,3^{-2S_k/N}(c/2)^{2k}<1.                       \tag{5}
\]
Indeed a nonzero evaluation on that term would give a rank-one quotient. Semistability bounds its squared normalized determinant above by that of the first term, which is at most \(g(M)\). The embeddingwise evaluation bound applied to its quotient metric would contradict (4). Choose any nonzero form \(p\) from that term. The Riemann sums \(S_k/(Nk)\) tend to \(\int_0^1\int_0^1\min(x/3,1-y)\,dx\,dy=4/27\), giving the asserted fixed range. At \(k=24\), \(S_k=2012,\ N=625\), and \(625^{625}<3^{4024}\), so (5) is strict at \(c=2\). [Canonical filtration and evaluation](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

Choose a power of two \(M_1\ge\max(4d,k+1,\lceil c\rceil+1)\) at most twice this maximum, and find a prime \(\ell\equiv M_1+3\bmod 2M_1\) by scanning the progression. It is different from three, larger than \(k,c\), and congruent to three modulo \(4d\). Linnik's theorem bounds its numerical size by a polynomial in \(d\) for fixed \(k\). It is inert in \(F\), with residue field of order \(\ell^d\), and its Frobenius on \(F\) is again \(\sigma\). [Linnik's least-prime theorem](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)

Choose a local basis of \(P\) at \(\ell\) and its consecutive conjugate as before. At one prime of \(K\) above \(\ell\), divide \(p\) in these coordinates by a coefficient of least valuation before reducing. The residue field is also \(\mathbb F_{\ell^d}\), since \(3\) has order \(d\) modulo \(4d\) for \(d\ge2\). The reduced form is nonzero. Substituting \(U=X^\ell,V=Y^\ell\) gives a nonzero homogeneous polynomial of degree \(k(1+\ell)\), since the indices \(i+\ell j\) are distinct for \(0\le i,j\le k<\ell\). Dividing \(w\) by its local content gives a primitive representative of its saturated line. Every sought line therefore has a projective residue among at most \(k(1+\ell)\) roots. Univariate factorization over the presented finite field and a test at infinity find these roots in time polynomial in the degree and in \(d\log\ell\).

For each listed projective point \(t\) take \(P_t\), the inverse image of its one-dimensional subspace in \(P/\ell P\). Then \([P:P_t]=\ell^d\), so \(g(P_t)=\ell\,g(P)\). The full saturated line matching \(t\) remains in \(P_t\). After complexification its scale is at most \((c/\ell)g(P_{t,K})<g(P_{t,K})\). A single rank-two canonical filtration suffices. Two independent saturated lines have product of their scales at least \(g(P_{t,K})^2\), by exterior volume and integral index. A line below the ambient scale is consequently the unique destabilizing line. Intersect the result with the original real \(P\), test rational field dimension and its original scale, and deduplicate. This checks every output in the original metric. Polynomial finite-field and HNF computations pay for every residue, including false roots.

## Tower cost and a fixed sequence of conjugates

At a real unary parent \(A\), the intrinsic scale \(g^*(A)\) is nondecreasing along a saturated half-field descent. This follows from the relative arithmetic–geometric mean for the local squared lengths and the integral child content. For any word \(w\) on the path, \(q(w)\ge g^*(A)\). The ratio of the two ring scales \(g(O_{\rm child})/g(O_{\rm parent})\) is below one, because the scale at real degree \(s\) is \(2^{1-1/s}\). Thus every word through \(c\,g^*(I)\) satisfies the ordinary edge test at each step. The tree has logarithmic depth and polynomial branching for fixed \(k\), including residue readout. Discard nodes with \(g^*>B\) at the supplied cap \(B\), and reselect reduced bases of the saturated child in the original metric coordinates. The cap bounds the child covolume and the least eigenvalue of the original Gram bounds the ordinary integral basis heights polynomially in bits. At a rational leaf the generator has squared length at least \(g^*(I)\), so only a constant number of multiples pass. The form module has fixed ring rank \(N\), and the fixed number of local basis products, rational circle moments and HNF operations preserve polynomial binary height. This gives the stated time including failed filtration calls and all tied words. [Tower and bit-height accounting](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#combining-the-two-branches)

For a fixed \(s\ge2\) use the \(s\) real-circle arguments \(w,\sigma w,\ldots,\sigma^{s-1}w\), each of degree \(k\). In a monomial with first-coordinate powers \(i_0,\ldots,i_{s-1}\), take
\[
 h_j=\min(\lfloor i_j/3\rfloor,k-i_{j+1}),\qquad
 \Delta_j=X_j^3Y_{j+1}-Y_j^3X_{j+1}\quad(0\le j<s-1).
\]
Divide the monomial by \(\prod_j(X_j^3Y_{j+1})^{h_j}\) and multiply the remainder by \(\prod_j(\Delta_j/3)^{h_j}\). These replacements consume different variables on adjacent edges. Lexicographic order on the \(i_j\) gives diagonal \(3^{-\sum h_j}\). The mean of \(\sum h_j\) is \((s-1)S_k/(k+1)^2\). The integral evaluation ideal is the product of all \(s\) conjugate content ideals to power \(k\). Thus (5) becomes
\[
      (k+1)^s\,3^{-2(s-1)S_k/(k+1)^2}(c/2)^{sk}<1 .
\]
At the same second prime, substitute \((X^{\ell^j},Y^{\ell^j})\) for the \(j\)-th argument. Base-\(\ell\) digits keep the resulting polynomial nonzero, of degree at most \(k(1+\ell+\cdots+\ell^{s-1})\). This is polynomial in \(d\) for fixed \(s,k\), even at small degrees where Frobenius conjugates repeat. The same one-residue HNF and filtration complete the readout. The limiting sufficient constant at fixed \(s\) is \(2\cdot3^{8(s-1)/(27s)}\). Choosing \(s,k\) as constants in that order gives every fixed \(c<2\cdot3^{8/27}\).
