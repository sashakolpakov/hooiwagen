# Two Frobenius primes for listing phases at an arbitrary ideal center

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\). For any written fractional ideal \(U\) let
\[
 H_U(x)=\sum_{\mathfrak p}|v_{\mathfrak p}(x)-v_{\mathfrak p}(U)|\log N\mathfrak p.
\]
For every fixed rational \(1<T<\sqrt2\,3^{4/27}\), one can list **all** \(\theta\in K^\times\) with \(\theta\bar\theta=1\) and \(H_U(\theta)\le n\log T\) in zero-error expected quantum time \(2^{O_T(\log^2(2n))}\operatorname{poly}(\beta)\), where \(\beta\) is the input bit length. Consequently every fixed rational \(1<C<2\) admits a complete list of the physical nonzero ball through \(C g(I)\) for **every** marked dyadic unary ideal with positive invariant metric. The latter result uses bounded-error quantum real-line and value searches. The constants can be large.

The earlier univariate interpolation listed phases for \(T<\sqrt2\). Interpolating jointly in a quotient and its conjugate gives an extra congruence at 3. A different prime with the same Frobenius turns one joint polynomial into a short list of residues. [Valuation rounding and the univariate evaluation lemma](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

## Local data on a recursive line

At a physical line \(zE\), \(E=\mathbb Q(\zeta_{2d})\) a standard subfield, write \(\theta=zb\). Discard lines with \(z\bar z\notin E\). Put \(m=n/d\). Average the valuations of \(U/(z)\) over primes above each prime of \(E\), with residue degrees as weights and divisor \(m\). Round their fractional parts against each of the \(m\) common thresholds \(0,1/m,\ldots,(m-1)/m\). Absolute distance to an integer is affine between neighboring integers. Thus for each true \(b\), some rounded ideal \(C_0\) has \(H_{C_0}(b)\le d\log T\). The next level computes centers again from the original input. [Rounding proof](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md#one-threshold-for-all-finite-places)

Take \(d\ge8\). Write \(\tau\zeta=-\zeta,\ \sigma\zeta=\zeta^3,\ A=C_0/\tau C_0,\ a=b/\tau b,\ D=\operatorname{den}((a)/A)\) in \(E\). We have \(NA=1,\ ND\le T^d\), and
\[
 a\bar a=h=\tau(z\bar z)/(z\bar z),\qquad N_{E/\mathbb Q}h=1.
\]
Indeed the weighted sum of the negative parts of the differences between the rounded valuation errors and their \(\tau\)-permutation is at most the weighted sum of their absolute values. The known weights \(h,\sigma h\) are totally positive. At two \(A,D\) are units locally. The residues of \(a\) modulo two are among \(1,\pi/\tau\pi\), where \(\pi=1-\zeta\). Remove the dyadic valuation of \(b\) and use the trivial action of \(\tau\) on local integers modulo two. For each possibility choose an HNF lift \(r\in A\). Then \(a-r\in 2AD^{-1}\), and \(\sigma a-\sigma r\in 2(\sigma A)(\sigma D)^{-1}\).

The order of \(3\bmod 2d\) is \(d/2\). Its element of order two is \(1+d\), since \(v_2(3^{d/4}-1)=\log_2 d\) for \(d\ge8\). Hence \(\tau\in\langle\sigma\rangle\). Every prime above 3 is fixed by \(\tau\), so \(a,A,D\) and their \(\sigma\)-images are units there. Frobenius gives \(\sigma a\equiv a^3\bmod\mathfrak p\) at each \(\mathfrak p\mid3\), including for fractional \(b\).

## A joint polynomial through the larger height

Fix \(k\), put \(N=(k+1)^2\), and use bidegrees \(0\le i,j\le k\). Away from 3 use the tensor coefficient lattice
\[
 M_0=\bigoplus_{i,j}(2A)^{-i}(2\sigma A)^{-j}(X-r)^i(Y-\sigma r)^j .
\]
At each prime above 3 replace the ordinary monomial basis there by
\[
 X^{i-3s_{ij}}Y^j(X^3-Y)^{s_{ij}}/3^{s_{ij}},\qquad
       s_{ij}=\min(\lfloor i/3\rfloor,k-j).
\]
All terms stay in the bidegree square. Ordering by \(X\)-degree yields a triangular change with diagonal \(3^{-s_{ij}}\). The replacement contains the monomial lattice by induction on \(X\)-degree using each numerator. It is contained in \(3^{-k}\) times that lattice. These local specifications therefore yield a global module \(M\) by HNF in \(3^{-k}M_0/M_0\), identifying the quotient with ordinary monomial coordinates locally at 3.

For \(F=\sum f_{ij}X^iY^j\) use the squared norm
\[
 \operatorname{av}_E\!\left(N\sum_{i,j}f_{ij}\bar f_{ij}\,h^i(\sigma h)^j\right).
\]
Evaluation at \((a,\sigma a)\) contracts to normalized coefficient trace by Cauchy–Schwarz at each embedding. Every evaluation lies in \(D^{-k}(\sigma D)^{-k}\), using the Frobenius congruence at 3 and the tensor basis elsewhere. The squared normalized determinant of \(M\), its Gram determinant to the power \(1/(dN)\), is
\[
                N\,2^{-2k}3^{-2s/N},\qquad s=\sum_{i,j}s_{ij}.
\]
Translation has determinant one, the place weights and both ideals have geometric mean or absolute norm one, and the enlargement has index \(3^{ds}\). Moreover \(s/N=(4/27)k+O(1)\). Integrating \(\min(x/3,1-y)\) over the unit square gives \(1/6-1/54=4/27\), with bounded error after rescaling the mesh and floors. Choose a fixed \(k=k(T)\) with
\[
                    N\,2^{-2k}3^{-2s/N}<T^{-4k}.                 \tag{1}
\]
For \(T=184/125\), \(k=60,\ N=3721,\ s=31790\) satisfy the integer inequality \(N^N184^{4kN}<2^{2kN}3^{2s}125^{4kN}\).

Compute the first canonical filtration term of \(M\). It is semistable with squared normalized determinant at most the left side of (1). If evaluation on it is nonzero, its image is a full-rank subideal of \(D^{-k}(\sigma D)^{-k}\), with squared normalized determinant at least \(T^{-4k}\). Its metric is contracted from the quotient by the kernel, and semistability bounds that quotient's squared normalized determinant from above by that of the term. This contradicts (1). Thus every polynomial in this term vanishes at every admissible pair. Take any nonzero \(F\). The filtration call has fixed field rank \(N\). [Canonical filtration](ALL_EQUAL_SLOPE_SUBSPACES.md)

## Extracting every quotient from one polynomial

Choose a power of two \(M_1\ge\max(2d,k+1,16T^4)\) at most twice that bound. Find a prime \(p\equiv M_1+3\bmod 2M_1\) by scanning the progression. Its class is primitive, so Linnik's least-prime theorem bounds its numerical size by \(O_T(d^{O(1)})\). This separates \(p\) from 3, ensures \(p>k\), and gives \(p\equiv3\bmod 2d\). The search uses polynomial bit time in \(d\) at fixed \(T\), including primality tests. [Linnik's theorem with effective constants](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)

Factor \(X^d+1\) modulo \(p\) and take any prime \(P\) above \(p\). Its residue degree is \(d/2\). The Frobenius at \(P\) is exactly \(\sigma\), and \(\tau\) fixes \(P\), so \(A,a,D\) are units there. Divide \(F\) by one nonzero coefficient of least \(P\)-valuation and reduce in the residue field. This operation is local, so denominators at other primes do not matter. The resulting \(\overline F\) is nonzero. Moreover
\[
        \overline F(X,X^p)\ne0,\qquad
        \deg \overline F(X,X^p)\le k(1+p).
\]
Its monomials have distinct exponents \(i+pj\) because \(0\le i\le k<p\). By Frobenius the reduction of every qualifying \(a\) is a root. Finite-field factorization lists the at most \(k(1+p)\) roots in time polynomial in \(d,p,\beta\). There is no enumeration of the residue field of cardinal \(p^{d/2}\).

For each returned residue, lift it and the original dyadic residue simultaneously to \(r'\in A\) by CRT. The true quotient satisfies \(a-r'\in2P A D^{-1}\), since \(D\) is locally trivial at 2 and \(P\). Apply the univariate first-term argument to
\[
                    O_E+(2P A)^{-1}(X-r')
\]
with metric weights \(2,2h\). Its squared normalized determinant is \(2/(2\sqrt p)=1/\sqrt p<T^{-2}\) by the choice of \(M_1\). Nonzero evaluation has squared normalized determinant at least \(T^{-2}\), as the image lies in \(D^{-1}\). Thus the first term yields a nonzero polynomial of degree at most one vanishing at every true quotient with this residue. A nonzero constant rejects the trial. Otherwise recover the single field root and verify \(a\bar a=h\) and \(a\tau a=1\). Solve \(b=a\tau b\) by exact linear algebra and retain the resulting line over \(E^\tau\). An irreducible joint curve, a common factor among all first-term polynomials and reciprocal factors all admit the same residue extraction.

## A fixed chain raises the phase radius

For \(s_0\ge2\) fixed take \(X_u=\sigma^u a\), \(0\le u<s_0\). Use the tensor of the shifted dyadic modules with the corresponding \(\sigma^u\)-conjugate centers, residues and weights. At 3 replace a box monomial of index \(j=(j_0,\ldots,j_{s_0-1})\), \(0\le j_u\le k\), by
\[
  \left(\prod_{u=0}^{s_0-1}X_u^{j_u-3h_u}\right)
  \prod_{u=0}^{s_0-2}\frac{(X_u^3-X_{u+1})^{h_u}}{3^{h_u}},
  \qquad h_u=\min(\lfloor j_u/3\rfloor,k-j_{u+1}),\quad h_{s_0-1}=0.
\]
Every exponent at site \(u\) is at most \(j_u+h_{u-1}\le k\), with \(h_{-1}=0\). Every nonleading monomial is lexicographically below \(j\), since its first replacement shifts three copies of \(X_u\) to one copy of \(X_{u+1}\). Thus the local module contains the ordinary monomial lattice by induction and lies in its multiple by \(3^{-(s_0-1)k}\). Glue in that finite HNF quotient exactly as for two variables. All evaluations are integral at 3 and have pole ideal contained in \(\prod_u(\sigma^u D)^{-k}\) elsewhere. With \(N_s=(k+1)^{s_0}\) the squared root determinant is
\[
     N_s 2^{-s_0k}3^{-2(s_0-1)(4k/27+O(1))}.
\]
Each edge has the same two-index marginal as in (1), so adjacency does not change the mean sum. The evaluation threshold is \(T^{-2s_0k}\). Choose fixed \(s_0\), then fixed \(k\) large enough, whenever \(T<\sqrt2\,3^{4(s_0-1)/(27s_0)}\). Taking the union over fixed \(s_0\) gives the full opening range.

At the reading prime \(p\), reduce the resulting nonzero joint equation as before and substitute \(X_u=X^{p^u}\). Its monomial exponents are distinct by base-\(p\) expansion, with numerical degree at most \(k(1+p+\cdots+p^{s_0-1})=\operatorname{poly}_{T}(d)\). The same rank-two interpolation recovers the actual quotient. For degrees \(d/2<s_0\) one can switch at once to the fixed-degree terminal search below. The bivariate constants alone suffice for the stated physical-ball consequence.

## Completing the list and the physical ball

There are at most \(m\) rounded ideals, two dyadic residues and at most \(k\sum_{j=0}^{s_0-1}p^j\) candidate residues per node for a chain of length \(s_0\). Thus its work outside the fixed-rank filtration calls is polynomial in \(n,\beta\), and the number of children is polynomial in \(n\) alone. In degree \(d\le4\), for each rounded center enumerate ideals \(C_0 V/W\) with integral \(NV,NW\le T^d\), test the prescribed absolute square \(1/(z\bar z)\) by the prescribed-generator algorithm and try its root multiples in \(E\). Here \(d,T\) are bounded. Multiply by \(z\), test the original height and norm-one condition, and deduplicate.

For the bit cost even of a false branch, take \(B_0=(2t)^n\), where \(t\) is a positive integer clearing denominators of \(U\). The theorem has \(T<2\). For a qualifying \(\theta\), its integral denominator has norm at most \(B_0\). Its actual denominator norm \(b_0\) clears \(\theta\), so \(b_0\theta\) times a power basis of \(E\) gives \(d\) orthogonal integral vectors of length at most \(B_0\) in \(O_K\cap\theta E\). At each step discard larger covolumes than \(B_0^d\) and refresh \(z\) from a reduced basis of this saturated line in the original coordinates. All intermediate HNF and local reductions, rational metric weights, filtration outputs and field arithmetic then have polynomially many bits, including on rejected nodes. The depth is \(O(\log n)\). Verified quantum integer factoring, verified finite-field factorization and the fixed-rank canonical filtration give the expected cost claimed above. [Original bit and saturation bounds](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md#termination-bit-cost-and-number-of-phases)

Finally, on any positive marked unary ideal take \(U=I/\bar I\). For \(w\in I\) the phase height satisfies \(\exp(H_U(w/\bar w)/n)\le t_w\), where \(t_w=\operatorname{GM}(\alpha w\bar w)/g(I)\). At \(t_w\le184/125\) the phase list gives its real line by solving \(w=(w/\bar w)\bar w\) with the known phase, and real-circle descent lists every physical word in the cap on that line. At \(t_w>184/125\) the scalar Laguerre test at parameter one works through every fixed \(C<2\), since \(\mathrm e(184/125)>4\), and the prescribed-value decoder applies. This preserves ties. It gives exact SVP whenever the minimum lies within the cap. On general inputs \(\mu(I)/g(I)\) can grow with the degree. [Real-line and large-value searches](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#combining-the-two-branches)
