# Frobenius readout on the quartic value ideal

Alexander Kolpakov

A nonzero polynomial in consecutive conjugates of the quartic tag gives a finite search for every physical zero through a supplied cap. The algorithm reads one residue of the tag, completes it in its fractional ideal, then inverts the exact tag. At the universal unary minimum cap the bounded-error expected quantum cost is
\[
  2^{O(\log^2(2n)+k\log(2+n+d))}\operatorname{poly}(\beta)
\]
for \(k\) consecutive slots, total degree \(d\), and written input length \(\beta\). Thus \(k\log(2+n+d)=O(\log^2(2n))\) suffices for the strict quasipolynomial rate. The relation must be supplied or separately acquired. The Frobenius specialization and affine completion are from the earlier affine-ball theorem. [Affine balls and consecutive Frobenius readout](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md) · [Exact fractional quartic inverse](../../ROTATION_INVARIANT_QUARTIC_TAG.md)

## The physical tag cap

Let \(K=\mathbf Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), put \(R=O_K\), \(\tau(\zeta)=\zeta^{-3}\), and choose any generator \(\sigma\) of \(\operatorname{Gal}(K/\mathbf Q(i))\). On a nonzero fractional ideal \(I\) take \(q(x)=\operatorname{av}_K(\alpha x\bar x)\), where \(\operatorname{av}_K=\operatorname{Tr}_{K/\mathbf Q}/n\) and \(\alpha\) is totally positive in \(K^+\). Its squared determinant scale is \(g=(NI)^{2/n}\operatorname{GM}(\alpha)\). Let
\[
   Y=W(x)=x^3\tau x,\qquad J=I^3\tau I,\qquad \gamma=\alpha^3\tau\alpha .
\]
Every tag belongs to \(J\). In fact the full set of tags generates \(J\) as an ideal. At each rational prime approximate a semilocal generator of \(I\) by an element of \(I\) with the same valuations at all places above that prime. Norms and geometric means give \(g_\gamma(J)=(NJ)^{2/n}\operatorname{GM}(\gamma)=g^4\). For \(h=\alpha x\bar x\), each conjugate of \(h\) is at most \(nB\) when \(q(x)\le B\). Hence
\[
   q_\gamma(Y)=\operatorname{av}_K(h^3\tau h)
          \le(nB)^3\operatorname{av}_K(\tau h)\le U=n^3B^4.             \tag{1}
\]
The normalized tag cap is \(U/g_\gamma(J)=n^3(B/g)^4\), independently of the shape of the metric. Assume \(B>0\); at zero the original zero word is tested directly.

Supply a written nonzero \(F\in K[T_0,\ldots,T_{k-1}]\), \(k\ge1\), of total degree at most \(d\). The words sought satisfy \(F(Y,\sigma Y,\ldots,\sigma^{k-1}Y)=0\) exactly. A nonzero constant has no solutions. In the rest take \(d\ge1\).

## A single residue-field equation

Choose a prime \(\ell\) whose exponent modulo \(2n\) represents \(\sigma\), with
\[
                         \ell>\max(d,8U/g_\gamma(J)).                      \tag{2}
\]
Take an integer \(T\) above the right side within a factor of two plus one, using exact powers to compare determinant scales. Take the smallest integer \(a>T\) in the required class modulo \(2n\), and a power of two \(M>a\) divisible by \(2n\) with \(M=O(T+n)\). Scanning \(a\bmod M\) with primality tests succeeds at \(\ell\le(2+T+n)^{O(1)}\) by Linnik's theorem. This charges the numerical threshold for arbitrary caps. [Linnik's theorem](https://www.impan.pl/shop/publication/transaction/download/product/83078)

Factor the cyclotomic polynomial modulo \(\ell\) to obtain a prime \(P\mid\ell\). This prime is unramified with residue degree \(n/2\) and Frobenius \(\sigma\), so \(\sigma P=P\). Select an element \(c\) of a written ordinary basis of \(J\) outside \(PJ\) by HNF membership. Its class is a basis for the one-dimensional \(R/P\)-space \(J/PJ\), and it generates \(J_P\). In \(F\) replace each \(T_i\) by \(\sigma^i(c)T_i\), then divide all coefficients by one of least \(P\)-valuation. The resulting polynomial is locally integral and has nonzero reduction \(\overline F_c\). These steps use arithmetic at the known prime \(P\), including when the ideal and the original coefficients have fractional denominators.

For \(Y\in J\) its residue coordinate is \(t=(Y/c)\bmod P\); the residue of \(\sigma^i(Y/c)\) is \(t^{\ell^i}\). Every desired tag gives a root of
\[
       G(T)=\overline F_c(T,T^\ell,\ldots,T^{\ell^{k-1}})\in(R/P)[T].       \tag{3}
\]
This formal polynomial is nonzero. Every exponent is at most \(d<\ell\); distinct monomials give distinct base-\(\ell\) integers. Its degree is at most \(D=d\ell^{k-1}\). List all residue-field roots by gcd and factorization, in expected time polynomial in \(D,n,\log\ell\) and the written data. For instance the gcd with \(T^{NP}-T\), computed by modular powering, isolates the distinct linear factors, and completeness of the returned factorization can be verified. The root count, including all false candidates, is at most \(D\). The argument also applies when the number of formal slots exceeds the order of \(\sigma\).

## Completing a tag and recovering the physical words

For each residue root lift \(t\) to \(\hat t\in R\) and take \(r=c\hat t\in J\). The possible tags are exactly in the residue coset \(r+PJ\) before applying the original conditions. The squared scale of its underlying lattice is \(g_\gamma(PJ)=(NP)^{2/n}g_\gamma(J)=\ell g_\gamma(J)>8U\). AM–GM and the fact that \((z)(PJ)^{-1}\) is integral give \(q_\gamma(z)\ge g_\gamma(PJ)\) for every nonzero \(z\in PJ\). Two tags through \(U\) would differ by a vector of squared grade at most \(4U\), so at most one can occur per root.

Compute the complete affine ball in \(PJ\) at target \(-r\) and cap \(U\); for each point \(z\) found the tag is \(Y=r+z\). The earlier \(3g/2\) affine list theorem applies directly. Alternatively its degree-one shifted interpolation proof uses \(\rho=2U\) on \(PJ\). The squared determinant times the evaluation bound is at most \(\sqrt{2\mathrm e U/g_\gamma(PJ)}<1\) by (2). A nonzero first-term linear equation gives at most one candidate and a nonzero constant rejects the branch. Exact coset and radius tests finish each branch. These are quasipolynomial fixed-ring-rank calls with polynomial-bit input. [Degree-one completion and full affine list guarantees](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md)

Test the actual field relation on each recovered tag. For \(Y\ne0\) use the exact fractional inverse of \(x^3\tau x=Y\), which returns every preimage, at most \(2n\), in polynomial written-bit time. For \(Y=0\) the only preimage is zero. Check every original membership condition and the original grade, exclude zero for homogeneous SVP, and deduplicate. This recovers all tied physical words satisfying the relation through the cap. If the relation is known to hold for one global minimizer, least cost among the verified words gives the global minimum. A global empty-ball certificate or a claim to list every tied minimizer requires the corresponding coverage hypothesis. [Fractional inverse and size bounds](../../ROTATION_INVARIANT_QUARTIC_TAG.md)

## Complexity and a general monomial

All HNF lifts, local normalizations and finite-field factorizations have bit cost polynomial in the written data and the numerical polynomial degree processed. Ordinary basis and metric bit lengths of \(PJ\) are polynomial in \(n,\log \ell\) and the original bits. The overall bounded-error expected quantum cost is at most
\[
  2^{O(\log^2(2n))}\,(2+n+d+n^3(B/g)^4)^{O(k)}\operatorname{poly}(\beta).
\]
This includes all roots of (3), even those with empty coset balls. Amplify the affine calls with a logarithmic number of repetitions in the root count for a constant total failure probability, using exact verification and taking the union. A correct-or-failure implementation of the fixed-rank degree-one filtration can instead be repeated until completion under its stated success guarantee. Verification of a candidate alone does not certify that an arbitrary incomplete list is exhaustive.

For homogeneous SVP, the Euclidean Minkowski cube bound gives \(\mu(I)\le ng\). Compute an outward dyadic rational \(B\) satisfying \(ng\le B\le2ng\) by comparing \(n\)-th powers. This makes the normalized tag cap at most \(16n^7\) and yields the cost stated above. More generally a polylogarithmic bound of higher fixed power on \(k\log(2+n+d)\) gives the corresponding \(\exp(\operatorname{polylog}n)\) rate. Using this outward cap does not establish that the input relation holds at a minimizer. The computation is valid at a supplied cap without any such assumption.

For a conjugate monomial \(Y=\prod_\rho (\rho x)^{a_\rho}\) of positive total degree \(m=\sum a_\rho\), use \(J=\prod_\rho(\rho I)^{a_\rho}\) and \(\gamma=\prod_\rho(\rho\alpha)^{a_\rho}\). Then \(g_\gamma(J)=g^m\) and \(q_\gamma(Y)\le n^{m-1}B^m\) by bounding all but one of the positive factors of \(\prod(\rho h)^{a_\rho}\) by \(nB\) before averaging. The same readout lists tag values at that normalized cap, charging the numerical degree, data expansion and prime-search cost. Recovering words from a general named tag additionally requires a priced inverse or an exact solver on each of its fibers. For example a relative norm can have an infinite rational fiber.
