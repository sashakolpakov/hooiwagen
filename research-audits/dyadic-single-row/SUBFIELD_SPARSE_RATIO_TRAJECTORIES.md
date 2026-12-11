# Recovering a cyclic minimum from a subfield ratio with few exceptions

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), with \(n\ge2\) dyadic. An odd modulus \(q>1\), units \(c_1,\ldots,c_r,\xi\bmod q\), and \(\xi^n=-1\bmod q\) specify
\[
 \Lambda=q\mathbb Z^{rn}+\mathbb Z u,\qquad
 u_{j,i}=c_j\xi^i\bmod q .
\]
The cost is the ordinary squared coefficient norm \(q_0\). For a nonzero label \(t\bmod q\), its cheapest word uses the centered integers \(y_{j,i}=[t u_{j,i}]_q\). Every track and every coefficient then has nonzero residue. The zero label has nonzero minimum \(q^2\). The cyclic reduction supplies these data and a decoder from every minimizing nonzero label on its outputs. [Cyclic coefficient reduction](SAME_RANK_CYCLIC_CUBE.md) · [Unit taps](POLYNOMIAL_BIT_PATH_CHARTS.md#a-single-path-for-the-all-input-reduction)

Choose a degree \(e\mid n\), \(m=n/e>1\), and \(F=\mathbb Q(\eta)\) with \(\eta\) a primitive \(2e\)-th root and \(O=\mathbb Z[\eta]\). This includes \(e=1,\eta=-1\). Allow any odd stride by replacing \(\xi\) with \(\alpha=\xi^j\), which gives a signed permutation of the physical coefficients. Group each reordered track into \(m\) packets
\[
 b_{a,k}=\sum_{h=0}^{e-1}y_{a,k+hm}\eta^h,\qquad
 b_{a,k+m}=\eta^{-1}b_{a,k}.
\]
The forward shift \(S b_k=b_{k+1}\) uses this signed or rotated boundary. For a ratio \(\theta\in F\), count the sites \((a,k)\) for which \(b_{a,k+1}\ne\theta b_{a,k}\).

**Recovery theorem.** For prime \(q\), a deterministic algorithm finds a label costing at most the cost of every nonzero centered word having at most \(s\) exceptions to a common ratio, for any allowed stride. If this class contains a global winner, it recovers an actual global winner. At composite \(q\) the same assertion holds for unit labels, and also for any label whose ratio is a local unit congruent to \(\alpha\) modulo the full ideal \(P=(q,\eta-\alpha^{-m})\). The time at fixed \(r\), including unsuccessful searches, is
\[
  2^{O(es+e\log(2e))}(rn)^{O(s+1)}\operatorname{poly}(\beta),
\]
where \(\beta\) is the expanded binary input size. In particular \(e,s=O(\log n)\) give time \(\exp(O(\log^2\beta))\). Exception amplitudes and the heights of the coefficients of \(\theta\) are unrestricted. The algorithm can reprice any candidate at its true label. Outside the coverage hypothesis the resulting incumbent is an upper bound.

## Acquiring the ratio

The packet lattice modulo \(qO\) is the line with coefficient vector \((1,\alpha^m,\ldots,\alpha^{(e-1)m})\). Its integral inverse image is the ideal \(B_e=qP^{-1}\), of norm \(q^{e-1}\). Indeed the \(e\) roots of \(Y^e+1\bmod q\) given by odd powers of \(\alpha^m\) differ by units. This follows modulo each \(p\mid q\) from the exact order \(2n\) of \(\alpha\bmod p\). At \(\eta=\alpha^{-m}\) the displayed packet evaluates to \(e\), and it evaluates to zero at every other root. All these facts hold at the full prime powers. Each packet of a unit label is a unit at every place of \(P\). The ratio at any unbroken edge for such a word therefore has residue \(\alpha\bmod P\).

For integral \(u,v\in O\) representing a nonzero projective point, use the absolute height
\[
 H([u:v])^e=\frac{\prod_{\sigma:F\hookrightarrow\mathbb C}
                    \max(|\sigma u|,|\sigma v|)}{N((u,v))}.
\]
This expression is unchanged by common scaling and \(H(\theta^L)=H(\theta)^L\). The last identity also follows place by place in the multiplicative definition of height. If a run has \(L\) unbroken edges, both endpoints are in \(B_e\) and their ratio is \(\theta^L\). Wrapping multiplies a packet by a root of unity. Every embedding of either endpoint has magnitude at most \(eq/2\). Their common ideal is contained in \(B_e\), so
\[
                         H(\theta)^L\le e q^{1/e}.                 \tag{1}
\]

Build the rank-\(2e\) integer lattice
\[
             M=\{(a,b)\in O^2:b-\alpha a\in P\}.
\]
It requires only one coefficient evaluation and integer normal form. Use squared coefficient norm \(q_F(a)+q_F(b)\), where \(q_F(a)=e^{-1}\sum_\sigma|\sigma a|^2\). Suppose \(\theta=b/a\) in an arbitrary integral presentation, and put \(\mathfrak c=(a,b)\). At the places of \(P\), its local congruence means \(b-\alpha a\in P\mathfrak c\). Thus every integral multiple \((z a,z b)\) with \(z\in\mathfrak c^{-1}\) lies in \(M\).

There is such a nonzero multiple of squared length at most \(2eH(\theta)^2\). Give \(\mathfrak c^{-1}\) the Euclidean norm with embedding weights \(\max(|\sigma a|,|\sigma b|)^2\) relative to \(q_F\). Its covolume is \(H(\theta)^e\), since the power basis of \(O\) has coefficient covolume one. Minkowski's cube bound gives a nonzero point of squared length at most \(eH(\theta)^2\). The sum of the two actual coefficient energies gives the claim. This argument does not require a principal common ideal.

Compute an ordinary shortest nonzero \((a',b')\in M\). If it is independent of \((a,b)\) over \(F\), then \(a b'-b a'\) is a nonzero element of \(P\mathfrak c\). Bounding each embedding by \(2\max(|\sigma a|,|\sigma b|)\max(|\sigma a'|,|\sigma b'|)\), and using AM–GM on the last factor, gives
\[
 q^{1/e}\le 2H(\theta)\sqrt{q_F(a')+q_F(b')}
             \le 2\sqrt{2e}\,H(\theta)^2.                         \tag{2}
\]
Consequently the reverse strict inequality forces \(a'\ne0\) and \(b'/a'=\theta\). It allows \(a',b'\) to share local factors.

Each track has at least one break, because \(S^m=\eta^{-1}\) and \(T^m-\eta^{-1}\) is irreducible of degree \(m>1\) over \(F\). It is the minimal polynomial of a primitive \(2n\)-th root over \(F\). Skip \(s<r\). Otherwise put \(d=\lfloor s/r\rfloor\). If \(m\le3d\), solve the entire eligible lattice problem in dimension \(rn\le3es\). In the remaining case there is a track with at most \(d\) breaks and a run of at least \(L=\lceil(m-d)/d\rceil\ge3\) unbroken edges. When
\[
                  2\sqrt{2e}\,(e q^{1/e})^{2/L}<q^{1/e},         \tag{3}
\]
(1) and (2) acquire every qualifying ratio from the one shortest-vector call. Otherwise \(q\le\exp(O(e\log(2e)))\), and all labels can be priced directly. Clearing the powers in (3) gives a comparison of integers of polynomial bit length.

There is an intrinsic version for prime or unit labels. Count the \(t\) sites on the full trajectories with \(b_{a,k+1}^2\ne b_{a,k}b_{a,k+2}\), using the same boundary convention. Every packet is nonzero, so these sites count changes in the individual ratios \(b_{a,k+1}/b_{a,k}\). If (3) fails at \(L=3\), scan the small modulus. Otherwise every ratio occurring at three consecutive transitions is the same acquired \(\theta\), by (1) and (2) applied separately to each run. A track cannot have a single ratio all around its cycle. Each run with a different ratio has length at most two, hence at most \(2t\) transitions over all tracks disagree with \(\theta\). If all runs have length at most two, then \(rn\le2et\) and ordinary exact search suffices. Thus the algorithm also covers \(t\) local changes without any specified common law. Conversely \(s\) exceptions to one ratio can cause at most \(2s\) local changes.

## Optimizing the whole trajectory

For each set of at most \(s\) exceptional packets, intersect \(\Lambda\) with \(a'Sb-b'b=0\) off those packets. Do this by HNF in the original coordinates. The operator \(a'S-b'\) is invertible on each \(F^m\) by irreducibility, including when \(a'=0\) and \(b'\ne0\). Hence the section has ordinary rank at most \(es\). In it, find a least-norm word outside the zero-label subgroup \(q\mathbb Z^{rn}\). In rank \(k\) this costs \(2^{O(k)}\operatorname{poly}(\beta)\) by exact CVP on the parity classes. In the class of a least eligible \(v\), another representative \(w\ne\pm v\) of no greater norm would give two shorter words \((v\pm w)/2\), at least one eligible. Compare all eligible representatives and reprice their labels. This also handles empty sections. An uncentered word found by the section may acquire a different exception set after repricing. Its energy can only decrease. [Parity-class argument and exact CVP](CYCLIC_PIVOT_PREFIX_SEARCH.md)

The same parity method suffices in the full-dimensional fallback. HNF, field arithmetic, the fixed-support equations, and the exact ordinary SVP calls use polynomially many bits per coordinate. For example \(M\) contains \(qO^2\), so an ordinary shortest pair has coefficient magnitudes at most \(q\). There are at most \(n\) strides and \(\sum_{h\le s}\binom{rm}{h}\) support trials. These bounds give the stated cost.

If a nonunit label has additive order \(q'>1\), use \(\xi\bmod q'\) and the track multipliers modulo \(q'\). After dividing the physical word by \(q/q'\), the reduced label is a unit and the packet equalities are preserved. Running all supplied divisors covers all their orders, with their acquisition and every run charged. For a factored prime power there are only \(O(\log q)\) runs. The unknown order at a general composite modulus need not be inferred from a single unbroken edge. [Earlier rational-integer ratios and arbitrary carry amplitudes](SPARSE_ROTATED_QUOTIENT_TAPES.md) · [Earlier arbitrary sparse filters with bounded carry energy](PATH_RADIX_COMPLEMENT.md#testing-the-actual-carry-ball)

### Certifying the support at a returned incumbent

Work in \(V=\Lambda/q\) and let \(C\) be the squared cost of any witnessed eligible incumbent in this normalization. Compute the ordinary relation lattice \(D=\{h\in\mathbb Z^r:\sum h_jc_j=0\bmod q\}\). For every \(x\in V\), the track combination \(h x\) belongs to \(R\). Thus \(C\|h\|^2<1\) forces \(h x=0\) throughout the cap. Acquire the real span of all these rows in at most \(r\) successful fixed-dimensional steps, each finding a shortest row outside the previously obtained span by the parity-class method. Compute \(A=\mathbb Z^r\cap\operatorname{span}(h)^\perp\) by HNF and its nonzero minimum \(\lambda\) by fixed-dimensional SVP. A nonzero witnessed incumbent ensures \(A\ne0\).

For any recovered public relation \(T=a'S-b'\), every \(Tx\) is integral. Indeed each packet of \(Ty\) vanishes away from \(P\) modulo \(q\), and at \(P\) the factor \(a'\alpha-b'\) vanishes. Every ordinary coefficient tuple of \(Tx\) also belongs to \(A\). Each packet position occupied on at least one track therefore costs at least \(\lambda\) in \(\|Tx\|^2\). If
\[
              \|T\|_{\rm op}^2 C < \lambda\big(1+\lfloor s/r\rfloor\big),
\]
every word through the incumbent has at most \(s\) track/site exceptions for this particular \(T\). The section search for that controller now certifies the global least eligible cost. This check applies to nonunit labels too. A rational positive-definiteness test compares the integer multiplication matrix of \(T\) to the stated bound. It replaces a bound on raw carry energy by a bound on occupied positions in the measured track lattice.

## Dense first words with two exceptional Gaussian packets

Take \(e=2\), \(m=n/2\ge4\), \(w=t+i\), and \(\ell=X-w\). Pick an arbitrarily large power of two \(M_0\), and an odd \(t>20(1+M_0^2)\) as follows. The two monic polynomials \((T+i)^m-i\) and \((T-i)^m+i\) have nonzero resultant. A common root would have distance one from both \(i\) and \(-i\), hence be zero, where the first polynomial does not vanish. Require \(t\) to be divisible by the odd part of the absolute norm of this resultant. The Gaussian integers \(U=w^m-i\) and \(\bar U\) are coprime. A common odd Gaussian prime would divide the resultant and \(t\), although \(i^m-i\) has norm two. The dyadic prime does not divide \(U\), since \(t+i\) is even at \(1+i\). Resultants, the permitted \(t\), and \(q=|U|^2\) have bit length polynomial in \(n+\log M_0\) if the least admissible \(t\) above the bound is taken.

It follows that \(R/(\ell)=\mathbb Z[i]/(U)\) is additively cyclic of odd order \(q\). Indeed the real and imaginary coefficients of \(U\) have gcd one, which gives Smith factors \(1,q\). In the physical fractional model take
\[
                  V=R^2+\mathbb Z(1/\ell,M_0/\ell).
\]
Its quotient by \(R^2\) is cyclic of order \(q\). Multiplication by \(X\) acts by a unit of order \(2n\) modulo every \(p\mid q\). The coefficients of \(q/\ell\) form one unit progression, because the class of \(1/\ell\) has order \(q\) and every coefficient is a unit multiple of the first. Both physical tracks of any nonzero label therefore have nonzero entries everywhere.

The singular values of \(\ell\) lie in \([t-2,t+2]\). The displayed fractional generator has cost at most \((1+M_0^2)/(t-2)^2<1\). On that cap put \(v_j=\ell x_j\in R\). Then \(v_2-M_0v_1\in\ell R\) has norm at most \((1+M_0^2)(t+2)/(t-2)<t-2\), so \(v_2=M_0v_1\). If \(q_0(v_1)\ge2\), the cost is at least \(2(1+M_0^2)/(t+2)^2\), above the incumbent. Thus all first words have \((v_1,v_2)=(v,M_0v)\) with \(v\) a signed axis. The class of \(1/\ell\) is a unit label, as are all these rotations. The forward controller \(wS-1=-S\ell\) has two occupied Gaussian packets and carry energy \(1+M_0^2\) on each such word. Gaussian integrality makes every pair on this controller line a Gaussian multiple of \((w,1)\), so shortest-vector acquisition gives this controller up to a unit. The certificate above finds the row \((M_0,-1)\) in its span and obtains \(\lambda=1+M_0^2\). The ratio \(\|T\|_{\rm op}^2C/\lambda\) is less than two, so one joint packet position suffices.

For every ordinary real binomial \(aX^j-b\) with odd \(j\) and \((a,b)\ne(0,0)\), the residual on that same first track has at least \(n/2\) occupied ordinary coefficients. The Gaussian packets of \(1/\ell\) are proportional to \(w^{m-1-k}\). Writing \(j=d\bmod m\) with \(1\le d<m\), the ratio between a shifted packet and its original is a Gaussian unit times \(w^d\) or \(w^{d-m}\). Neither can be real, since \(w/\bar w\) is a nontorsion Gaussian phase for \(t>1\). Every Gaussian packet of the real-binomial residual is therefore nonzero. This comparison concerns the undifferenced real-binomial support test. The amplitude-independent optimization uses the shared field ratio at the two physical tracks.
