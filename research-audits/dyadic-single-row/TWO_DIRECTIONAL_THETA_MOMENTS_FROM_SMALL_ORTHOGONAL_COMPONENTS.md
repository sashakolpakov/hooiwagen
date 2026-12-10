# Computing two-directional theta moments from small orthogonal components

Let \(L\) be a positive integral unimodular lattice of dimension \(n\), presented with an orthogonal decomposition into integral components of rank at most \(d\). For a marked unary dyadic input this decomposition is computable deterministically from its original Gram and marking. Let \(\ell_1,\ell_2\) be two integral linear readings on \(L\). In each component \(C\) form the saturated lattice \(A=C\cap\operatorname{span}_{\mathbb Q}\{\ell_1^\#|_C,\ell_2^\#|_C\}\), identifying each restricted reading with its metric dual in \(C\). Put \(G=\max_C\det\operatorname{Gram}(A)\), with empty determinant one. The number \(G\) is measured on the written input. In particular \(G\) is polynomial if the two dual squared norms are polynomial. Multiplying either probe by a nonzero integer preserves this span.

For a numerical grade cutoff \(J\), the algorithm computes every mixed moment
\[
  \sum_{x\in L:\,\|x\|^2=j}\ell_1(x)^a\ell_2(x)^b,
  \qquad 0\le j\le J,\quad a+b\le k ,
\]
in deterministic classical time \(2^{O(d)}\operatorname{poly}(n,G,J,k,\beta)\), where \(\beta\) is original bit length, including the probes. Thus \(d=O(\log^2 n)\), \(G=\exp(O(\log^2 n))\) and polynomial \(J,k\) give strict quasipolynomial time. This covers arbitrary polynomials in the two readings and the grade, including their zonal harmonic projections. The unweighted small-component theta algorithm computes the ordinary coefficients by scalar modularity. Directions breaking the component symmetries require actual shifted components and their individual multiplicities. [Recovering the decomposition](ORTHOGONAL_DECOMPOSITION_AT_ARBITRARY_CYCLOTOMIC_CONDUCTOR.md) · [Unweighted small-component calculation and growing examples](THETA_READOUT_AT_A_RATIONAL_IMAGINARY_TIME.md)

## The perpendicular cosets

Each \(C\) has Gram determinant one, since the component determinants are positive integers of product one. Write \(M=C\cap A^\perp\). Projection maps \(C\) onto \(A^\#\): every integral functional on the primitive group \(A\) extends to \(C\), and \(C=C^\#\). Its kernel is \(M\). Consequently \([C:A\perp M]=\det\operatorname{Gram}(A)=\det\operatorname{Gram}(M)\). Take the even sublattice \(M_0=\{v\in M:\|v\|^2\in2\mathbb Z\}\), of index at most two. The discriminant group of \(M_0\) has order at most \(4G\). Integer normal forms produce \(C/(A\perp M_0)\) with at most \(2G\) pairs of cosets in \(A^\#\) and \(M_0^\#\). Empty summands can be handled directly. A rank-zero perpendicular contributes the single constant coefficient one.

On each such pair all readings depend only on the \(A\)-projection. Enumerate the points of its shifted \(A\)-coset through squared radius \(J\) by rank-at-most-two lattice enumeration. Differences are integral and have length at least one, so each list has \(O(1+J)\) points. What remains is an exact table of the **unweighted** shifted \(M_0\) coefficients through \(J/2\) in the convention \(q^{\|v\|^2/2}\), \(q=e^{2\pi i\tau}\). The next calculation avoids enumerating the entire large ball at that radius.

## A negative-weight expansion with a uniform cutoff

Pad \(M_0\) by \(0\le h\le7\) copies of the even line with Gram \(2\), making an even lattice \(E\) of rank \(r\equiv0\bmod8\), \(r\le d+7\). Its discriminant group \(D=E^\#/E\) has cardinality \(K\le512G\). Write \(\theta_\xi=\sum_{v\in E+\xi}q^{\|v\|^2/2}\). In the padded zero coset, dividing by the known theta series of the padding recovers each required \(M_0\)-coset series; this scalar series has constant coefficient one.

Set \(b=r+2\), \(\Delta=q\prod_{\ell\ge1}(1-q^\ell)^{24}\), and \(F_\xi=\theta_\xi/\Delta^b\). The vector \(F\) has weight \(w=r/2-12b\), a negative multiple of four. Poisson summation gives the unitary Weil matrices for the ordinary weight-\(w\) transformation, with
\[
  \rho(T)_{\xi\xi}=\exp(2\pi i\|\xi\|^2/2),\qquad
  \rho(S)_{\xi\eta}=K^{-1/2}\exp(-2\pi i\langle\xi,\eta\rangle).
\]
The usual signature phase is one because \(8\mid r\); division by \(\Delta^b\) introduces no multiplier. Components at \(\xi\) and \(-\xi\) agree. There are no poles in the upper half plane. Each component has exponents in a single integer translate of \(\|\xi\|^2/2\), of denominator at most \(2K\).

Compute all negative and zero Fourier coefficients by listing every shifted coset through squared radius \(2b\), then multiplying the truncated series by \(\Delta^{-b}\). To price the enumeration, the different points of **each** shifted ball have pairwise squared distances in \(\{1,\ldots,8b\}\). The polynomials \(\prod_{j=1}^{8b}(\|Y-x\|^2-j)\) separate these points, bounding their number by \(\binom{r+16b}{r}=\exp(O(r+1))\). Deterministic Voronoi precomputation and exact closest-vector search cost \(2^{O(r)}\operatorname{poly}(\beta)\). Traverse the in-ball Voronoi edges from one closest point, or return empty if its cost exceeds \(2b\). Each nonclosest point has a strictly closer facet neighbor. All closest points are connected by edges of the Delaunay face of the query, since the incident Voronoi cells can be linked through their common query point. This includes ties on the boundary. The same separating-polynomial estimate bounds the sum of the initial theta coefficients in a coset. The sum of coefficients of \(q^b\Delta^{-b}\) through exponent \(b\) is at most \(e^b\prod_{\ell\ge1}(1-e^{-\ell})^{-24b}=\exp(O(b))\). The total absolute mass of all polar coefficients is therefore at most \(K\exp(O(r+1))\). [Exact Voronoi algorithms](../../NATIVE_FREQUENCY_SEARCH.md)

For clarity, write \(F_\eta[m]\) for the coefficient at its actual rational exponent \(m\), and put \(s=1-w\). For \(\nu>0\) in the exponent progression of component \(\xi\), the vector-valued Rademacher formula is
\[
 F_\xi[\nu]=2\pi\sum_{\eta,m<0}F_\eta[m]\left(\frac{|m|}{\nu}\right)^{s/2}
  \sum_{c\ge1}\frac{\mathcal K_{\xi\eta}(\nu,m;c)}{c}
     I_s\!\left(\frac{4\pi\sqrt{|m|\nu}}c\right).
\]
In the above convention the summand of \(\mathcal K\) for a reduced \(a\bmod c\) is
\(\exp(-2\pi i(\nu a+m d')/c)\rho(A)_{\xi\eta}\), where \(A=\bigl(\begin{smallmatrix}a&(ad'-1)/c\\c&d'\end{smallmatrix}\bigr)\) and \(ad'\equiv1\bmod c\). At \(c=1\) take \(A=S\). This is the expansion at the cusp \(a/c\); the weight phase \(i^w\) is one. Integer changes of either cusp lift cancel with the corresponding \(T\)-factor. The entries of every \(\rho(A)\) have modulus at most one, so \(|\mathcal K|\le c\). Constant coefficients were computed from the original closed short balls. [Rademacher formula, Appendix A, equations (A.1)–(A.5)](https://arxiv.org/pdf/hep-th/0502157#page=32)

Let \(J'\ge1\) bound every positive exponent needed, for instance \(J'=\lceil J\rceil+b+1\). When \(c\ge4\pi\sqrt{bJ'}\), the Bessel argument is at most one. Its convergent series gives \(I_s(z)\le e(z/2)^s/\Gamma(s+1)\) there. After the \(c\)-sum is stopped at \(H\ge4\pi\sqrt{bJ'}\), its total absolute tail is at most
\[
  2\pi e\left(\sum_{\eta,m<0}|F_\eta[m]|\right)
    \frac{(2\pi b)^s}{\Gamma(s+1)}\frac{H^{1-s}}{s-1}.
\]
The displayed polar mass may be computed exactly. Also \(s=1+12b-r/2=\Theta(r+1)\), so the factorial ratio is at most \(\exp(O(r+1))\). Start at \(\lceil4\pi\sqrt{bJ'}\rceil+1\) and double until the tail is below \(1/8\). An absolute constant times \(K(1+\sqrt{bJ'})\) suffices. This bound holds for every component, including classes with no original point at the requested exponent.

Compute the finite part with certified absolute error below \(1/8\) and round the real part to its nearest integer. The values are integers since both original factors have integral expansions. The Euclidean algorithm writes \(A\) as a word in \(S,T\), with powers of the diagonal \(T\) evaluated directly. Rational phases, the unitary matrices and positive Bessel series can be evaluated with interval arithmetic. The finite calculation has polynomially many operations in \(K,r,J'\); its nonphase factors have polynomial bit magnitude, by \(|m|\le b,\ \nu\ge1/(2K)\) and \(z\le4\pi\sqrt{bJ'}\). The positive Bessel series has factorial denominators and reaches a geometric tail after polynomially many terms in \(r,z\) and the requested precision. These bounds allow an absolute error budget per summand with polynomially many bits, also in the presence of cancellation. Multiplication by \(\Delta^b\), followed by division by the padding's zero-coset series, gives the exact desired integer table.

## Combining the original readings

Combine each projected point with the coefficient table of its actual perpendicular coset. Squared energies add. At each grade keep the truncated Taylor polynomial in \(z_1,z_2\) of \(\exp(z_1\ell_1+z_2\ell_2)\) through total degree \(k\). Multiplication of these polynomial arrays across orthogonal components is exact; equivalently store integer derivatives and use binomial coefficients in the product. This costs a polynomial in \(n,J,k,G,\beta\). Powers of binary-large readings cost their bit lengths. The final coefficients count only points of the original \(C\)-cosets and retain all their multiplicities.

For numerical evaluation at the fixed time \(iy=i(n+1)/n\), suppose the supplied weight has degree \(k\) and satisfies \(|P(x)|\le A_0\|x\|^k\) off zero, with \(\log^+ A_0\) bounded from its coefficients and the dual norms of the probes. The separate zero term is known. Unimodular integrality gives at most \(3^n j^{n/2}\) points at grade \(j\ge1\) by packing. With \(u=(n+k)/2\), use \(j^u\le\max(1,2u/(\pi e))^u e^{\pi j/2}\). Taking \(J=O(P_0+n+\log^+ A_0+(n+k)\log(2+n+k))\) with a sufficiently large absolute constant bounds the omitted tail of \(\sum_x P(x)e^{-\pi y\|x\|^2}\) by \(2^{-P_0-2}\). The exact finite table then gives \(P_0\) fractional bits with polynomial working precision. The increasing-degree and increasing-precision cases both keep the initial \(d\)-dimensional enumeration at squared radius \(O(d)\).

As a numerical check on the multiplier, take \(E=D_8=\{x\in\mathbb Z^8:\sum x_i\ \text{even}\}\), \(b=10,w=-116\). Its four discriminant cosets have representatives \(0,e_1,\tfrac12\mathbf 1,\tfrac12\mathbf 1-e_1\). Direct coefficient multiplication for \(\theta_\xi/\Delta^{10}\) gives \(54186718947834998656\) at exponent \(1\) in the zero coset, \(272106083664953687424\) at exponent \(3/2\) in the vector coset, and \(1267252999551307317248\) at exponent \(2\) in each spinor coset. Independent evaluation of the displayed Kloosterman and Bessel terms for \(1\le c\le7\) at 115 decimal digits rounded to the same four integers. This finite comparison also checks a fractional Fourier progression; the uniform stopping rule above uses its own certified tail.

For an arbitrary large indecomposable input, the polar list for its perpendicular lattice is a new geometric computation. The theorem's quasipolynomial conclusion requires the measured component and discriminant bounds, or another verified way to compute that polar list within budget.
