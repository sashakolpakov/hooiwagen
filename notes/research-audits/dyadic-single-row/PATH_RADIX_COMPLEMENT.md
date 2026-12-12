# Testing a small complementary modulus on the unary path

Alexander Kolpakov

Let \(V=\mathbb Z^n+\mathbb Z u/Q\), with \(u\bmod Q\) of order \(Q\), \(J^{-1}u\equiv\xi u\bmod Q\), and \(\xi^n=-1\bmod Q\). The following search tests every odd Galois power for a binomial denominator clearer whose complementary index and condition allow a strict quasipolynomial computation. It returns an actual minimizing vector of \(V\) on success. [Cyclic source and word transport](SAME_RANK_CYCLIC_CUBE.md) · [Path chart](POLYNOMIAL_BIT_PATH_CHARTS.md)

For each odd \(j\bmod 2n\) let \(\eta=\xi^j\bmod Q\) and take the binary relation lattice \(b\equiv a\eta\bmod Q\). A nonzero pair gives \(T=bI-aJ^{-j}\) with \(TV\subset\mathbb Z^n\). Its determinant is \(a^n+b^n\) since \(j\) is odd and \(n\) is even dyadic. The index is \(H=(a^n+b^n)/Q\). For \(|a|\ne|b|\) put \(K=(|a|+|b|)/\big||a|-|b|\big|\), an upper bound on the singular-value ratio.

If \(\binom nk>H\), two weight-\(k\) binary vectors have the same residue modulo \(TV\). Their nonzero difference \(y_0\) has squared length at most \(2k\). Hence a physical minimizer \(x\in V\) costs at most \(\|T^{-1}y_0\|^2\), giving \(\|Tx\|^2\le2kK^2\). Enumerate all integral vectors of squared length at most this bound, as sums of at most \(\lfloor2kK^2\rfloor\) signed unit coordinates since \(\|y\|_1\le\|y\|^2\). Check nonzero membership in \(TV\), evaluate \(\|T^{-1}y\|^2\) exactly, and transport the least word back. This costs \(n^{O(1+kK^2)}\operatorname{poly}(\beta)\), including rejects. No actual collision has to be found before the search.

**Acquisition.** Given budget \(h=O(\log n)\) set \(H_{\max}=\binom{n}{h}\) for integer \(1\le h\le n/2\). Require \(H<H_{\max}\) and some \(k\) with \(\binom nk>H,\ kK^2\le h\). If \(2(QH_{\max})^{2/n}<Q\), take a Euclidean shortest nonzero relation pair by ordinary Gauss reduction for each \(j\). Every passing pair has squared norm at most \(2(QH_{\max})^{2/n}\), hence its determinant against the shortest pair is strictly smaller in magnitude than \(Q\) and divisible by \(Q\). They are collinear. The shortest pair divides the passing pair by an integral scalar inside the relation lattice, preserves \(K\), and gives no larger \(H\). Thus composite moduli and nonprimitive ordinary pairs are covered. Otherwise \(Q^{n-2}\le2^nH_{\max}^2\), so direct enumeration of \(Q\) labels is within the same bound for \(n\ge4\). Bounded degrees also admit fixed-dimensional SVP. Integer powering prices the comparisons in binary. All failures are charged. This particular test uses only \(|a|\ne|b|\).

For \(t\ge3\) odd, \(Q=(t^n+1)/2\) and \(\xi=t\), take a generating geometric progression. The pair \((b,a)=(t,1)\) has \(H=2,\ K\le2\) even when \(Q\) is enormous. The test finds the slope from the input. [Related full-modulus scalar radix decoder](../../../manuscripts/power-gadget/scalar.tex) · [Earlier binomial pivot](CLASSICAL_BINOMIAL_PIVOT.md)

**Coverage.** Write \(\rho(V)=\mu_V/(\det G_V)^{1/n}\). Since \(g(TV)=H^{2/n}\), the same collision proves \(\rho(V)\le K^2\rho(TV)\le2kK^2/H^{2/n}\). Canonical classes with \(\rho=\Omega(n)\) consequently defeat the specified budget, simultaneously for all tested binomials. A bounded-distortion near-isometry preserves this linear order. This concerns the sparse-collision computation. In rank \(r>1\) the same scalar clearer on all tracks has index \((a^n+b^n)^r/Q\ge Q^{r-1}\), so the unary small-complement argument cannot be imported unchanged.

## Testing the actual carry ball

The determinant condition can be replaced by a directly verified bound on the physical objective. Let \(D=rn\) and take
\[
 V=\mathbb Z^D+\mathbb Zu/Q,\qquad J^{-1}u\equiv \xi u\bmod Q,\qquad
 \operatorname{ord}_{(\mathbb Z/Q)^D}(u)=Q>1 .
\]
Here \(J\) acts by the native signed shift in each of \(r\) tracks and \(\xi^n=-1\bmod Q\). The requested nonzero-label minimum \(m\) is the squared minimum on \(V\setminus\mathbb Z^D\): for each nonzero label \(k\) the least lift is given by centering all entries of \(ku/Q\). The excluded zero label contains the entire integer lattice. For ordinary SVP on \(V\), also compare the known integer minimum one.

Let \(P\in\mathbb Z[X]\) be nonzero of degree less than \(n\) with \(P(\xi)=0\bmod Q\), and put \(T=P(J^{-1})\). Then \(TV\subseteq\mathbb Z^D\); \(T\) is invertible over \(\mathbb Q\) by irreducibility of \(X^n+1\). Compute \(M(P)=\|T\|_{\rm op}^2=\max_{\sigma}|P(\sigma\zeta)|^2\), where \(\zeta=\zeta_{2n}\). Comparisons with rationals can equivalently use exact positive-semidefiniteness of \(aI-T^{\mathsf T}T\). Fix an integer budget \(d\ge1\). Enumerate the integral vectors of squared norm at most \(d\) in \(D^{O(d)}\) bit operations up to a polynomial in the input length, using signed unit sums of length at most \(d\). Test membership in \(TV\setminus T\mathbb Z^D\) by HNF. Among hits take one of least exact physical cost \(b=\|T^{-1}y\|^2\). Decline on no hit. Otherwise accept if
\[
                                 M(P)b\le d+1.                    \tag{1}
\]
Every unexamined carry has **integer** squared norm at least \(d+1\), hence physical cost at least \((d+1)/M(P)\). Thus the accepted lift attains \(m\), including equality in (1) when only one winner is sought. Recover its label by solving \(Qx\equiv ku\bmod Q\) with Bézout coefficients for \(\gcd(Q,u_1,\ldots,u_D)=1\), and reprice the centered representative. A sufficient condition for a hit and certification is \(M(P)m\le d\). This follows by applying \(T\) to a true optimal lift. A different sufficient condition is \(\kappa(T)^2 h\le d\), where \(h\) is the least squared norm in \(TV\setminus T\mathbb Z^D\) and \(\kappa(T)\) is the singular-value ratio: a carry attaining \(h\) supplies an incumbent at most \(h/\sigma_{\min}(T)^2\). Testing (1) needs no lower singular bound or supplied incumbent. For \(Q=1\) there is no nonzero label.

**Projected track bound.** Every projection \(I_j\) of \(V\) to one copy of \(K\) is a fractional \(R\)-ideal containing \(R\). Indeed it is closed under the signed shift, and \(I_j/R\) is a quotient of the cyclic group \(V/\mathbb Z^D\), of order at most \(Q\). Thus \(N I_j\ge1/Q\). For any nonzero \(z\in I_j\), \((z)\subseteq I_j\) gives \(|N_Kz|\ge N I_j\), and the coefficient norm satisfies \(\|z\|_2^2\ge |N_Kz|^{2/n}\) by Parseval and AM–GM. Every nonzero physical vector has at least one such track. In particular \(m\ge Q^{-2/n}\) at **all** ring ranks. This uses the native coefficient metric on the cyclic target.

**Complete binomial acquisition.** For each odd \(j\) consider \(P=b-aX^j\), reducing exponents modulo \(X^n+1\). Parseval gives \(a^2+b^2\le M(P)\). A filter passing (1), or satisfying \(M(P)m\le d\), therefore has
\[
                         a^2+b^2\le(d+1)Q^{2/n}.
\]
If this bound is less than \(Q\), its determinant against a Gauss-shortest relation vector in the index-\(Q\) lattice is less than \(Q\) and divisible by \(Q\); hence the two are collinear. A shortest generator of that relation line divides the proposed pair by an integer. Scaling \(P\) down decreases all carry lengths for the same physical lifts, preserves membership of the recovered physical words in their cosets, and decreases \(M(P)\). Therefore the shortest relation also passes whenever any relation passes. Check only this pair at each \(j\). Otherwise \(Q^{n-2}\le(d+1)^n\); direct label enumeration has polynomial cost in \(d+1\) for \(n\ge4\). At \(n=2\) one can instead use the sparse-filter enumeration below. This acquisition also handles equal coefficient magnitudes.

## All sparse scalar clearers, at arbitrary coefficient height

Fix a support \(S\subset\{0,\ldots,n-1\}\), \(|S|=\ell\). Its relation lattice is
\[
 C_S=\{(a_j)_{j\in S}\in\mathbb Z^S:\ \sum_{j\in S}a_j\xi^j=0\bmod Q\}.
\]
It has an HNF basis of polynomial bit length. Evaluation \(R\longrightarrow\mathbb Z/Q,\ \zeta\mapsto\xi\) is a surjective ring map; its kernel has norm \(Q\). Any nonzero \(a\in C_S\) gives a nonzero element \(P_a(\zeta)\) of that ideal, so
\[
 Q^{1/n}\le |N_K P_a(\zeta)|^{1/n}\le\|a\|_2\le \sqrt{M(P_a)}.       \tag{2}
\]
For a filter that passes (1), \(M(P_a)m\le d+1\). The projected track bound shows that every passing filter occurs in the coefficient ball \(\|a\|_2\le\sqrt{d+1}\,Q^{1/n}\), regardless of its numerical coefficients.

Use, for example, squared radius \((d+1)\lceil Q^{1/n}\rceil^2\), computed by integer roots. Packing with the first inequality of (2) bounds the number of relations in this enlarged ball by \((1+4\sqrt{d+1})^\ell\). Enumerate all of them in time \(2^{O(\ell)}(1+4\sqrt{d+1})^\ell\operatorname{poly}(\beta)\): compute Voronoi-relevant vectors in the support lattice and traverse neighbors of in-ball points starting at zero. Every nonzero in-ball lattice point has a strictly shorter neighbor since the relevant halfspaces define its Voronoi cell and the origin lies closer to zero. The traversal has at most \(2(2^\ell-1)\) neighbor tests per visited point. Test (1) for each nonzero relation, pricing every integral carry trial. [Exact Voronoi algorithm](https://eccc.weizmann.ac.il/report/2010/014/) · [Output-sensitive traversal in an integral ball](MIXED_COMPONENT_SCHUR_DECODING.md)

Trying all supports of size at most \(s\) has deterministic bit cost
\[
            n^{O(s)}(1+\sqrt{d+1})^{O(s)}D^{O(d)}
                      \operatorname{poly}(\beta),
\]
where \(\beta\) is the written length of the cyclic data. This is strict quasipolynomial for \(s,d=O(\log D)\). A successful filter supplies a minimizing nonzero label. Failure excludes every filter passing the stated test within the support and carry budgets. A necessary condition for such a filter, without any sparsity assumption, is \(Q^{2/n}m\le d+1\) by (2). On unary inputs this bounds the normalized nonzero-label minimum. A large normalized minimum can therefore defeat the certificate even if every support is tried.

## Separation from small complementary index

For every dyadic \(n\ge4\) take \(H=2^n+1,\ t=2+2H\), \(Q=(t^n+1)/H\), and \(\xi=t\bmod Q\). The modulus is odd and all these integers have polynomial bit length in \(n\). In \(R\), \(H\) is a multiple of \(2-\zeta\), so \(U=(t-\zeta)/(2-\zeta)\) is integral. The quotient \(R/UR\) is a quotient of the cyclic evaluation ring \(R/(t-\zeta)R\) and has order \(Q\). It is the ring \(\mathbb Z/Q\) with \(\zeta\mapsto t\). Its integer coefficient dual is \(V=\bar U^{-1}R\), since the coefficient lattice \(R\) is unimodular. Equivalently \(V=R+\mathbb Z(1,t,\ldots,t^{n-1})/Q\). The filter \(t-J^{-1}\) sends \(V\) exactly onto \((2-\bar\zeta)R\), with complementary index \(H\). The carry \(2-\bar\zeta\) is outside \((t-\bar\zeta)R\) by ideal norms and has squared cost 5. The squared condition ratio is at most \(((t+1)/(t-1))^2\), so a fixed carry budget suffices.

In this family **no** odd-power binomial has complementary index \(\exp(O(\log^2 n))\) for all large \(n\). If a binomial with index \(H'\) did, then
\[
   \max(|a|,|b|)\le(QH')^{1/n}=(1+o(1))\,t/2<t .
\]
Using \(t^n=-1\bmod Q\) to swap the two coefficients and adjust signs if necessary, the relation becomes \(b\equiv a t^e\bmod Q\) for \(1\le e\le n/2\). Since \(t\ge 2^{n+1}\), \(|a|t^e+|b|<Q\) for large \(n\), so \(b=a t^e\) in the integers. No nonzero pair with the stated coefficient bound can satisfy this. Thus pricing the first image carry covers a family missed by every binomial with small complementary index.

The extension to several nonidentical tracks can be seen concretely in \(V=R^r+\bar U^{-1}R(1,g_2,\ldots,g_r)\) with fixed small integral polynomials \(g_j\), for example \(g_2=1+\zeta\). The first projection ensures the same cyclic index \(Q\) and scalar \(\xi\) for the inverse shift. The same filter produces the nonzero-label carry \((2-\bar\zeta)(1,g_2,\ldots,g_r)\) of bounded squared length at fixed rank. Its complementary index is \((t^n+1)^r/Q\), at least \(Q^{r-1}\). When \(g_2=1+\zeta\), it acts invertibly on the odd quotient since its norm is 2, so every nonzero label also has nonzero second-track residue.

## A hierarchy in the support of an acquired filter

There are polynomial-bit unary cyclic inputs on which a three-term filter certifies the answer at carry budget \(d=1\), while **every** binomial fails (1) through \(d=\lfloor\log_2 n\rfloor\). Put \(\theta=\zeta+\zeta^2\). It generates \(K\): if \(w+w^2=\zeta+\zeta^2\) for a conjugate \(w\ne\zeta\), then \(1+w+\zeta=0\). Two complex units summing to \(-1\) are the primitive cube roots, impossible here. Compute \(A=[R:\mathbb Z[\theta]]\) by the determinant of the coefficient columns of \(1,\theta,\ldots,\theta^{n-1}\). Choose an odd multiple \(t>2n^2+20\) of the odd part of \(A\), of polynomial bit length. Then
\[
 C=(t+\theta)R,\qquad R/C=\mathbb Z/Q,\qquad Q=|N_K(t+\theta)|
\]
with \(Q\) odd. Indeed, at every odd prime dividing \(A\), \(\theta=\zeta(1+\zeta)\) is a unit; at 2, \(t+\theta\) is a unit. At every other prime \(R_p=\mathbb Z_p[\theta]\), whose quotient by \(t+\theta\) is generated additively by 1. Combining these local facts proves the asserted cyclic quotient, and HNF gives the integer residue \(\xi\) of \(\zeta\). On \(V=C^\#=(t+\bar\theta)^{-1}R\), the displayed three-term filter has image \(R\). Every unit coordinate gives a nonzero label, and the squared condition ratio is at most \(((t+2)/(t-2))^2<2\). Thus a unit carry satisfies (1) with \(d=1\).

After shifting by a monomial, a proposed filter with at most two sites is supported in \(\{0,j\}\). If it passes (1), write its value \(P=(t+\theta)z\), \(z\in R\). Equations (1) and (2) give \(\|z\|_2\le\sqrt{d+1}(t+2)/(t-2)\). Off the two sites, \(tz_i=-(\theta z)_i\) and \(|(\theta z)_i|\le2\|z\|_2<t\). Both \(z\) and \(\theta z\) must therefore be supported on the same two sites. For \(j\ne\pm1\bmod n\) the two translates of \(\{1,2\}\) are disjoint, and neither can be contained in \(\{0,j\}\). For \(j=1\), the product with \(a+b\zeta\) is \(a\zeta+(a+b)\zeta^2+b\zeta^3\); for \(j=-1\) the product with \(a+b\zeta^{-1}\) is \(b+(a+b)\zeta+a\zeta^2\). Both force \(a=b=0\). A singleton also fails. These arguments use \(n\ge8\) and allow every exponent difference and every integer coefficient.

The support gap can grow. Take a set \(S\subset[1,n/4]\) of \(l\ge3\) sites with distinct nonzero ordered differences modulo \(n\), and with 1 as its only odd site. Then \(\theta_0=\sum_{j\in S}\zeta^j\) generates \(K\), since a Galois automorphism fixing it has to fix the unique odd exponent, including its sign. Let \(A=[R:\mathbb Z[\theta_0]]\) and put \(\theta=A\theta_0\). All prime factors of \([R:\mathbb Z[\theta]]\) divide \(A\), by scaling the columns of the power basis. Choose \(t>n^3 A l\), \(t=1\bmod A\), with \(t+A l\) odd. This is possible also for even \(A\), and requires polynomially many bits. At primes dividing \(A\), \(t+\theta\) is now a unit; at all other primes the preceding monogenic quotient argument applies. Its norm \(Q\) is odd. Again the \(l+1\)-term filter has full image \(R\) and passes (1) at \(d=1\).

Suppose \(P=(t+\theta)z\) passes (1) at \(d\le n\) with support at most \(l-1\). As above, \(\|z\|_2\le\sqrt{d+1}(t+Al)/(t-Al)\), and \(|(\theta z)_i|\le Al\|z\|_2<t\). Thus \(z,\theta z\) are supported in \(\operatorname{supp}P\). Let \(a\) be the number of occupied sites of \(z\), \(1\le a\le l-1\). The \(a\) translates of \(S\) intersect in at most one site per pair. Consequently at least \(al-2\binom a2=a(l-a+1)\ge l\) sites occur exactly once: each multiply covered site of multiplicity \(v\) accounts for \(v\le2\binom v2\) incidences. A unique incidence gives one nonzero signed coefficient even after negacyclic folding. This contradicts the support bound on \(\theta z\).

For example, take an odd prime \(p\asymp\sqrt n/20\) and use 1 together with the \(p-1\) even sites \(2(2pi+[i^2]_p)\), \(1\le i<p\), where \([\,\cdot\,]_p\in[0,p-1]\). All sites lie in \([1,n/4]\) for sufficiently large \(n\). Equality of two differences between even sites fixes the difference of their reduced squares in \([-(p-1),p-1]\) modulo \(2p\), hence in the integers. It then fixes \(i-j\), and \((i-j)(i+j)\bmod p\) determines both indices. Odd differences use the unique odd site and are distinct. No cyclic folding identifies two of these signed differences. A prime in the indicated constant-factor interval can be found by scanning, using Bertrand's postulate. This gives \(l=\Theta(\sqrt n)\), with polynomial-bit cyclic inputs and a one-carry certificate, while every scalar filter of support \(<l\) fails even at \(d=n\). The input construction supplies the larger filter; the sparse search above does not recover it at quasipolynomial cost.

## Acquiring a dense filter from the unary dual

Write \(C=\ker(R\to\mathbb Z/Q)\) for the evaluation ideal of a unary native input with odd \(Q>1\), and \(g=Q^{2/n}\). Then \(V=C^\#\): the shift condition gives \(u_j=u_0\xi^j\bmod Q\), with \(u_0\) a unit by the order hypothesis. The inclusion \(V\subset C^\#\) and the equal indices over \(R\) also prove this identity. For every fixed \(c>0\), a quasipolynomial quantum algorithm recovers a minimum nonzero label whenever
\[
                       \mu(C)\le (1+c\log(n)/n)\,g.                  \tag{3}
\]
The procedure demands no support bound on the shortest word of \(C\). Run the rank-one threshold search on \(C\) through a fixed radius ratio, say \(5/4\), using rational comparisons with \(g\) or integer powering. One full-shell threshold call at the integer cutoff followed by minimizing the listed grades finds an exact shortest filter \(T\) when \(\mu(C)\le5g/4\). If none exists, decline. Run (1) on the conjugate multiplier \(\bar T\) at a budget \(d=O_c(1+\log n)\). This has strict quasipolynomial cost including failures. The fixed finite set of degrees before (3) implies the \(5/4\) test can instead be handled in fixed dimension, as can the other bounded-degree exceptions below. [Strict rank-one threshold search](../../TRACE_BOUND_EXACT_SVP.md)

Here are the cost and coverage estimates. Write \(a_\sigma=|\sigma T|^2/g\) over the \(n/2\) conjugate pairs. Under (3), \(\operatorname{GM}a\ge1\) because \(Q\mid N_K T\), and
\[
  \sum_\sigma(a_\sigma-1-\log a_\sigma)\le(c/2)\log n,\qquad
  [R:\bar T V]=|N_KT|/Q\le n^{c/2}.
\]
In particular \(\max a_\sigma=O_c(1+\log n)\). There are \(O_c(\log n)\) places with \(a_\sigma<1/2\), and their sum of \(\log(1/a_\sigma)\) is \(O_c(\log n)\), since each such summand is at most \(1+(a_\sigma-1-\log a_\sigma)\).

Choose a fixed integer \(k=k(c)\). Group the \(\binom nk\) binary weight-\(k\) vectors according to their residue modulo \(\bar T V\). In each group, also register at every place \(a_\sigma<1/2\) the real and imaginary parts of their embedding readings in intervals of width \(k\sqrt{a_\sigma}\). The readings lie in \([-k,k]\), so the total number of buckets is at most
\[
        n^{c/2}\prod_{a_\sigma<1/2}(2+2/\sqrt{a_\sigma})^2
                    \le n^{O(c)}.
\]
The exponent is independent of \(k\). For example there are at most \((c/2)\log(n)/(\log 2-1/2)\) bad places, and each logarithmic bucket contribution is at most \(2\log4+\log(1/a_\sigma)\). Taking \(k=\lceil20(c+1)\rceil\) suffices for large \(n\). A nonzero difference \(y\in\bar T V\) from one bucket has coefficient norm squared at most \(2k\). The good places have \(|\sigma y|\le2k\) and \(a_\sigma\ge1/2\); the other places satisfy \(|\sigma y|^2\le2k^2a_\sigma\). Thus
\[
                          \|y/\bar T\|_2^2\le8k^2/g.                \tag{4}
\]

For fixed \(k,c\), all sufficiently large inputs satisfying (3) have \(g>2k\). Otherwise \(q_0(T)\le4k\), and integrality gives \(\|T\|_1\le4k\). Hence \(0<a_\sigma\le16k^2\), using \(g\ge1\). Uniform strong convexity of \(a-1-\log a\) on this interval gives \(\operatorname{av}(a_\sigma-1)^2=O_{k,c}(\log n/n)\). The variance of \(|\sigma T|^2\) is consequently \(o(1)\). By coefficient Parseval this variance is the sum of the squares of the nonconstant **integer** coefficients of \(T\bar T\). It eventually vanishes, giving \(T\bar T=q_0(T)\in[1,4k]\). But every odd \(p\mid Q\) divides \(T\bar T\) under the evaluation map modulo \(p\), and the order of \(\xi\bmod p\) is \(2n\), so \(p\ge2n+1\). This is impossible. All constants here are effective, for example by \((a-1-\log a)''\ge(16k^2)^{-2}\) on the indicated interval.

Now \(|N_K y|\le(2k)^{n/2}<Q\le |N_K T|\), so \(y\notin\bar T R\). Equation (4) gives \(m\le8k^2/g\). Since \(M(T)=g\max a_\sigma\), the dense filter satisfies \(M(T)m=O_c(1+\log n)\) and the enumerated integral carry ball certifies the answer. One may use \(\max a_\sigma\le4+2c\log n\), from \(a-1-\log a\ge a/4\) at \(a\ge4\). The embedding buckets only prove existence; the algorithm never has to compute their real boundaries. The nearly constant principal denominators in the support hierarchy meet (3) for all large \(n\), since \(t>n^3 A l\) and \(\mu(C)/g\le((t+Al)/(t-Al))^2\).

For comparison, there is a class-specific obstruction to **small integral images themselves**. On a proportion \(1-e^{-\Omega(n)}\) of unary ideal classes (also within the unitary image), every nonzero \(x\in I\) and every \(f\ne0\) with \(fI\subset R\) have \(A_K(fx)>c_0n^{3/4}\). Consequently \(q_0(fx)\ge A_K(fx)^2>c_0^2 n^{3/2}\), even for a shortest \(x\) and a dense, input- and word-dependent multiplier. This excludes bounded integral carry enumeration there, independently of the computational cost of finding \(f\). It is a statement about actual scalar readings on the original ideal. A compiler using a different module, nonscalar measurement, or metric need not retain this particular bound. [Ideal-class minimum, assertion 2](../../IDEAL_CLASS_MINIMUM.md)

**Dense dual control with primal normalized minimum tending to two.** Retain the Sidon table \(S\), \(|S|=l=\Theta(\sqrt n)\), and put \(a=[R:\mathbb Z[\theta_0]]_{\rm odd}\), \(\pi=1-\zeta\). Choose \(t>n^3al\) with \(t=1\bmod a\) and \(t=l\bmod2\). Put \(F=t+a\theta_0\) and \(C=(F/\pi)R\). In \(R/\pi^2\) we have \(2=0\) and \(\zeta^j=1-j\pi\). The unique odd site of \(S\) gives \(v_\pi(F)=1\). Thus \(C\) is integral with odd norm \(Q=|N_KF|/2\). At an odd prime dividing \(a\), \(F\) is a unit. At all other odd primes \(a\theta_0\) generates the localized order, and \(\pi\) is a unit; quotienting by \(F\) is cyclic as above. This again gives a computable integral evaluation modulo \(Q\).

The image \(\bar F V=\bar\pi R\) has squared minimum 2: its coefficient vectors have even coefficient sum, and \(1-\bar\zeta\) attains 2. That word is outside \(\bar F R\) by norms. All singular values of \(F\) are between \(t-al\) and \(t+al\), so
\[
   \frac{2}{(t+al)^2}\le m\le\frac{2}{(t-al)^2},\qquad
   2^{-2/n}(t-al)^2\le g\le 2^{-2/n}(t+al)^2.
\]
Hence \(mg\longrightarrow2\), whereas \(F\in C\) proves \(\mu(C)/g\le1+O(1/n)\). The dense dual algorithm applies even though the primal normalized minimum eventually exceeds the constant in the cited threshold search.

Every passing alternative filter \(P=Fz\) through \(d=O(\log n)\) has \(z\in\pi^{-1}R\), \(\|z\|_2\le\sqrt{d+1}(t+al)/(t-al)\). The sole coset of \(\pi^{-1}R/R\) outside \(R\) is represented by \(\pi^{-1}=(1+\zeta+\cdots+\zeta^{n-1})/2\); its coefficient norm squared is at least \(n/4\). Consequently \(z\in R\) for large \(n\), and the preceding unique-incidence proof excludes all filters of support \(<l\). The named filter \(F\) passes at \(d=2\), since its squared condition ratio tends to one. Thus the dual method applies on inputs simultaneously outside the sparse carry search and beyond the known primal determinant-scale threshold.

## A stopping test using the full measured spectrum

This test applies to all the native ring ranks above. Let a scan through squared integral carry norm \(d\) find a nonzero-label lift of physical cost \(b\). Take any \(\eta>0\). Among the \(n\) complex embeddings, let \(f\) be the fraction with \(|\sigma T|^2>\eta\), counting conjugate places separately. Set \(D_0=\lfloor M(T)b\rfloor\) and \(F(u)=u-fu^2\). The returned word is minimum if \(D_0\le d\), or if
\[
                 \min\{F(d+1),F(D_0)\}\ \ge\ \eta b.               \tag{5}
\]
To prove this, consider any strictly cheaper lift \(x\) with integral carry \(z=\bar T x\), and put \(U=\|z\|_2^2\). The choice of conjugate multiplier does not change the argument for \(T x\). We have \(U\le D_0\). On the places with squared multiplier at most \(\eta\), the unweighted contribution to \(U\) is at most \(\eta q_0(x)<\eta b\). At each other place, for any number of tracks,
\[
             \sum_j|\sigma z_j|^2\le\sum_j\|z_j\|_1^2
                          \le\left(\sum_j\|z_j\|_2^2\right)^2=U^2
\]
by integrality. Hence \(F(U)<\eta b\). Concavity puts the minimum of \(F\) on the interval \([d+1,D_0]\) at one of its endpoints. This excludes every unseen strictly better word under (5). For the entire first shell, use strict inequality in (5) or ensure all tied carries satisfy \(U\le d\). The original condition (1) remains valid separately, including its boundary case.

For a general filter, try the distinct eigenvalues of its one-track \(T^\mathsf{T}T\) as \(\eta\). Exact real-root isolation, multiplicities, and comparison with rationals have polynomial bit cost. If a chosen threshold between eigenvalues succeeds, the preceding positive eigenvalue has the same \(f\) and a smaller right-hand side. One may also directly test a given positive algebraic \(\eta\); in particular \(2Q^{2/n}\) has degree at most \(n\). A rational multiple of \(M(T)\) can be floored exactly by comparisons of fixed algebraic numbers. Thus acceptance can be checked from a named filter and a priced incumbent even on inputs for which no spectral promise has been supplied.

## The stronger dense-dual bound

For every fixed \(c>0\), the unary algorithm extends in **strict quasipolynomial time** to
\[
                  \mu(C)\le\bigl(1+c(\log_2 n)^2/n\bigr)\,g,
                  \qquad g=Q^{2/n},\quad Q>1\text{ odd}.            \tag{6}
\]
It recovers the whole nonzero-label minimum shell in the following proof. Denote \(L=\log_2 n\). Acquire an exact shortest \(T\in C\) through ratio \(5/4\) by the previously cited threshold algorithm; the complexity includes all rejected grades and the precision needed for the original integer grade search. Set
\[
   \tau=\left\lceil (n/2)(q_0(T)/g-1)\right\rceil,\qquad
   \phi(a)=a-1-\log a,\qquad a_\sigma=|\sigma T|^2/g .
\]
The integer \(\tau\) is computable by integer powering and comparison. Here and in the estimates below, \(\sigma\) ranges over the \(n/2\) conjugate pairs. In fact
\[
             \log [R:\bar T V]+\sum_\sigma\phi(a_\sigma)
                    =(n/2)(q_0(T)/g-1)\le\tau.                    \tag{7}
\]
Thus the number of places with \(a_\sigma<1/2\) is at most \(6\tau\), their sum of \(\log(1/a_\sigma)\) is at most \(7\tau\), and at most \(4\tau\) places satisfy \(a_\sigma>2\). Also \(\max a_\sigma\le4+4\tau\).

Take the least \(k\ge1\) with \(\binom nk>2^{37\tau}\), searching only \(k\le n/2\). For \(\tau=O_c(L^2)\) and all large \(n\), such a \(k\) exists and \(k=O(1+\tau/L)=O_c(L)\), by \(\binom nk\ge(n/k)^k\). The binary-vector buckets from (4) now number at most \(\exp(\tau+12\tau\log4+7\tau)<2^{37\tau}\) for \(\tau>0\), and there is just one at \(\tau=0\). Their collision gives \(0\ne y\in\bar T V\) with \(q_0(y)\le2k\). On the good places, \(1/a_\sigma\le2\), so **Parseval** bounds their total contribution to \(gq_0(y/\bar T)\) by \(2q_0(y)\le4k\). At each low place the contribution before averaging is at most \(2k^2\). It follows that
\[
                       gq_0(y/\bar T)\le4k+24\tau k^2/n.           \tag{8}
\]

As above, \(g>2k\) uniformly for sufficiently large \(n\), even when \(k\) grows at the indicated rate. Otherwise \(q_0(T)\le(5/4)g\le3k\), so \(a_\sigma\le9k^2\). The second derivative of \(\phi\) is at least \(1/(81k^4)\) there and along the segment to 1. By (7) the variance of \(|\sigma T|^2\) is at most \(1296 k^6\tau/n=o(1)\). The integral coefficient Parseval argument forces \(T\bar T=q_0(T)\le3k\), impossible since \(2n+1\le p\mid q_0(T)\) for any \(p\mid Q\). Therefore \(y\notin\bar T R\) by its norm, and (8) implies \(gm\le4k+1\) once \(24\tau k^2\le n\).

Every winning integral carry \(z=\bar T x\) consequently has \(U=q_0(z)\le U_0=(4+4\tau)(4k+1)\). Its contribution from the places \(a_\sigma>2\) is at most \(8\tau U_0^2/n\), by the integral Fourier bound used in (5). The other places contribute at most \(2gm\). Thus **all** winners have
\[
              U\le 2(4k+1)+8\tau U_0^2/n\le 8k+3.                \tag{9}
\]
The last inequality holds for all sufficiently large \(n\) since \(\tau=O_c(L^2)\) and \(k=O_c(L)\). Enumerate the integral carries through \(d=8k+3\), remove the zero label, and return every word of least physical cost. This costs \(n^{O_c(\log n)}\operatorname{poly}(\beta)\) after the strict quasipolynomial quantum acquisition of \(T\). For obtaining one winner, (5) at \(\eta=2g\) also certifies the resulting incumbent: if \(D_0>d\), then \(D_0\le U_0\), \(f\le8\tau/n\), and throughout \([d+1,D_0]\) we have \(F(u)\ge d+1-8\tau U_0^2/n>2gm\).

For an algorithm with bounded cost also on failures, use an integer upper bound for \(c\). Decline if the measured ratio is outside (6), or if the \(5/4\) search fails and \(cL^2/n\le1/4\). Before using (9), check its elementary guards \(g>2k,\ 24\tau k^2\le n,\ 8\tau U_0^2\le n\). The cases with \(cL^2/n>1/4\), or with a valid (6) reading but no suitable \(k\) or a failed guard, have \(n\) bounded solely in terms of the fixed \(c\). They may use ordinary fixed-dimensional exact search. For example, enumerate \(V\) by increasing norm using its Voronoi-relevant neighbors until the first nonintegral point, completing its ties as needed. Every nonintegral optimum lies in the centered cube, so its cost is at most \(n/4\). There are only dimension-boundedly many integral predecessors. The number of tied nonintegral points is also bounded in fixed dimension: they occur in finitely many boxes of diameter less than one within the radius-\(\sqrt n/2\) ball, and within each such box their pairwise differences are either zero or nonintegral words of norm at least \(\sqrt m\); equivalently, packing directly at separation \(\min(1,\sqrt m)\) on the radius-\(\sqrt m\) sphere bounds the whole optimal shell. The purely algebraic guards and integer comparisons avoid computing bucket boundaries or entropy logarithms on the input.

**Trying every dyadic valuation.** The preceding test also succeeds if (6) holds for any of the \(n+1\) ideals \(C_j=\pi^j C\), \(0\le j\le n\), using \(g_j=(2^jQ)^{2/n}\) in place of \(g\). Perform the same capped threshold search on all \(C_j\), with all failures charged. For a returned \(T\in C_j\), the carry ideal \(\bar T V\) lies inside \(\bar\pi^jR\), with relative index \(|N_KT|/(2^jQ)\). This relative index is exactly the term in (7) for \(g_j\). Use twice the binary weight-\(k\) vectors as the bucket inputs: they belong to \(2R\subseteq\bar\pi^jR\). Thus only the relative index is charged, even at large \(j\). Double the archimedean bin widths. The difference satisfies \(q_0(y)\le8k\), and its weighted cost obeys \(g_jq_0(y/\bar T)\le16k+96\tau k^2/n\). For all sufficiently large \(n\) one has \(g_j>8k\) by the same variance proof: boundedness by \(8k\) puts \(q_0(T)\le10k\), while the odd prime divisor of \(Q\) would divide this integer were \(T\bar T\) constant. Then \(y\notin\bar T R\) by \(|N_K y|\le(8k)^{n/2}<|N_KT|\). The estimate for every winning carry becomes \(U\le32k+3\) for all large \(n\). Use the same explicit guards with \(U_0=(4+4\tau)(16k+1)\), \(g_j>8k\) and \(96\tau k^2\le n\). For one winner, (5) provides a measured stopping test. This argument searches the original \(V\) at every trial. It does not change the objective to optimization on \(C_j^\#\).

**Separation of the two dual thresholds.** Let \(j=\lfloor(\log_2 n)^2\rfloor\), \(j<n/2\), and \(\theta=(1-\zeta)^j\). The element \(\theta\) generates \(K\). A conjugate with the same complex value must have \(|1-\sigma\zeta|=|1-\zeta|\); only \(\zeta,\bar\zeta\) qualify, and their ratio after taking the indicated powers is \((-\zeta^{-1})^j\ne1\). Take an even \(t>n^3 2^j\) divisible by the odd part of \([R:\mathbb Z[\theta]]\), with polynomially many bits. Put \(F=t+\theta\), \(C=F\pi^{-j}R\). At each bad odd prime dividing that index, \(\theta\) is a unit since \(|N_K\theta|=2^j\); at each other odd prime the localized \(\theta\)-order is maximal. As \(v_\pi(t)\ge n>j\), \(C\) is integral, of odd norm \(Q=|N_KF|/2^j\), with cyclic quotient generated by 1.

If \(J\) is the least power of two at least \(j\), then every nonintegral word in \(\pi^{-j}R\) has squared coefficient norm at least \(n/(4J)\). In fact \(2z\bmod2\) is then a nonzero multiple of \((1+X)^{n-J}\) in \(\mathbb F_2[X]/(X^n+1)\). Its coefficients are a repeated nonzero block of length \(J\), since \((1+X)^{n-J}=\sum_{h<n/J}X^{hJ}\) and the multiplier can be reduced modulo \(X^J+1\). Thus \(\mu(\pi^{-j}R)=1\) for large \(n\). The singular values of \(F\) lie in \([t-2^j,t+2^j]\), giving
\[
   \frac{\mu(C)}{Q^{2/n}}
       =2^{2j/n}(1+O(2^j/t))
       =1+(2\log 2+o(1))j/n.
\]
This is outside (3) at every fixed constant and satisfies (6). Also \(\bar F V=\bar\pi^jR\) has integral minimum two: coefficient parity gives the lower bound and \(1-\bar\zeta^J\) attains it since \(v_\pi(1-\zeta^J)=J\). This carry has nonzero label by the norm comparison, so \(mQ^{2/n}\to2\).

Even on this family, every filter \(P\) passing (1) through \(d=O(\log n)\) has more than \(j\) occupied coefficients. Indeed \(z=P/F\in\pi^{-j}R\) has squared cost \(O(d+1)<n/(4J)\), by (2) and the lower singular bound for \(F\). It is integral. Off \(\operatorname{supp}P\) the equation \(t z_i=-(\theta z)_i\) forces both sides to vanish, since \(\|\theta z\|_\infty\le2^j\|z\|_2<t\). If the support has at most \(j\) sites, it has a cyclic gap of \(j\) empty sites because \(j(j+1)<n\) for large \(n\). A common signed rotation puts the empty gap in the last \(j\) coordinates. Then the product \((1-X)^jz(X)\) has no wrap and is a nonzero polynomial supported on at most \(j\) sites. This is impossible: a nonzero polynomial supported at \(v\) distinct exponents has multiplicity at most \(v-1\) at 1, by the Vandermonde determinant of its first \(v\) falling-factorial derivatives. The full \(F\) filter passes at \(d=2\) since its squared condition ratio tends to one.

The same construction separates the dyadic trials from the unmodified dual test. For \(j=\lfloor n^{1/3}\rfloor\), the gap proof and all its estimates still hold, while \(\mu(C)/g-1\asymp n^{-2/3}\) exceeds the right-hand excess in (6). The trial \(C_j=FR\) has normalized minimum at most \(((t+2^j)/(t-2^j))^2=1+O(n^{-3})\). For a fixed positive limiting excess, take \(j=n/16\) at large dyadic \(n\). Here \(J=j\), so every nonintegral word of \(\pi^{-j}R\) costs at least four and its minimum remains one. Thus \(\mu(C)/g\to2^{1/8}\) and \(mg\to2^{7/8}>1.73346\), while \(C_j=FR\) again satisfies the dyadic trial. This last example asserts the two normalized ratios and the successful trial; the cyclic-gap estimate above used \(j(j+1)<n\).
