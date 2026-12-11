# Exact ideal membership and dyadic decoding for conjugate phases

Alexander Kolpakov

Let \(n=2^k\ge2\), \(R=\mathbb Z[\zeta]\), \(\zeta=\zeta_{2n}\), and \(F=\mathbb Q(\zeta)\). Take any even integer \(T\ge2\), put \(H=T^n+1\), and use one exponent \(e_j\in\mathbb Z\) for each odd \(1\le j<n\). Define
\[
 f_j=T-\zeta^j,\qquad
 \gamma_j=\zeta^{-2j}\frac{f_j}{f_{-j}}
          =\frac{1-T\zeta^{-j}}{1-T\zeta^j},\qquad
 \Gamma(e)=\prod_j\gamma_j^{e_j}.
\]
Given a fractional coefficient ideal \(I\) by an integer basis, a nonzero field seed \(y\), and optionally a residue \(\rho\in R/2^hR\), there is a deterministic classical polynomial-bit algorithm for
\[
                 y\Gamma(e)\in I,\qquad \Gamma(e)\equiv\rho\bmod 2^h.
                 \tag{1}
\]
It returns a field element and its exponents, or certifies emptiness. It can also count the exponent vectors. The same bounds apply with **any** precision \(\pi^a\), \(\pi=1-\zeta\), including a partial final rational bit. All phases have relative norm one, so the entire search retains the physical Hermitian profile of \(y\). The time is polynomial in \(n,\lceil a/n\rceil,\log(T+1)\) and the written ideal and seed size. A norm bound below gives polynomial time in the written size even for a binary precision exponent and a compact explicit target lift. Intersecting the specified marked line with the lattice and pulling the intersection back to \(F\) computes \(I\) in an arbitrarily scrambled integral input basis. [Coefficient-ideal and physical-profile acquisition](NAMED_PROFILE_FIELD_REALIZATION.md)

## The exact ideal conditions without factoring

The \(n\) conjugate ideals \((f_a)\), for all odd \(a\bmod 2n\), are nonunit, odd and pairwise coprime. Each has norm \(H\). A prime dividing two of them divides the difference of two distinct dyadic roots of unity, whose norm is a power of two. Moreover \(\prod_a f_a=H\). These assertions permit different prime ideals above the same rational prime to be treated independently.

Put \(A=(y)I^{-1}\). Compute a positive integer \(D_0\) such that \(D_0R\subseteq A\subseteq D_0^{-1}R\). Common denominators of bases of \(A\) and \(A^{-1}\) suffice. Set \(L=\lceil\log_2 D_0\rceil\). For any solution \(|e_j|\le L\). Indeed an odd prime ideal dividing \(f_j\) gives the lower bound and one dividing \(f_{-j}\) gives the upper bound. At either site \(|v_P(A)|\le v_p(D_0)\le L\) by unramifiedness, and \(v_P(f_{\pm j})\ge1\).

For each \(j\), compute the integral element \(C_j=H/(f_j f_{-j})\). Retain precisely the integers \(e\in[-L,L]\) passing
\[
                         A\,(\gamma_j)^e(C_j)^L\subseteq R.                 \tag{2}
\]
Ideal inclusion is an HNF calculation. At the primes in \(f_j f_{-j}\) this is the exact requirement on \(e\). At the primes in \(H\) outside that pair, \(C_j^L\) absorbs every possible negative valuation of \(A\). At primes outside \(H\) the test requires \(A\) integral there. Consequently the Cartesian product of the surviving sets is exactly the set of exponents satisfying the original ideal constraint. This also detects an inadmissible dyadic valuation of the seed. There are at most \((n/2)(2L+1)\) tests and the ideals, elements and products in them have polynomial bit size. For example, \(\log H=O(n\log(T+1))\) and the exponents used are bounded numerically by the bit length of \(D_0\).

## Separating the exact dyadic reading into levels

Write \(R_2=R\otimes\mathbb Z_2\). Every \(\gamma_j\) and its inverse have odd power-basis denominators, so all reductions in (1) are defined. If a primitive physical target \(y\Gamma(e)\equiv y_*\bmod 2^h I R_2\) is supplied, require \(v_\pi(y)=v_\pi(I)\), where \(\pi=1-\zeta\). Then \(I R_2/y=R_2\), so (1) uses \(\rho=y_*/y\bmod 2^hR_2\). A quotient of negative valuation fails. A list of readings at every conjugation is equivalent to one reading after checking that the conjugate data agree.

For a general physical target modulo \(\pi^a I R_2\), compute \(t=v_\pi(y)-v_\pi(I)\) by ideal inclusion at the known dyadic prime. The valuations of \(\gamma_j\) there are zero. A negative \(t\) fails membership. If \(t\ge a\), every admissible product has zero residue. If \(0\le t<a\), the target must have the same valuation as \(y\); divide it by \(y\) and use precision \(\pi^{a-t}\).

For \(h=0\) only the ideal condition is present. For \(h\ge1\), require \(\rho\equiv1\bmod2\). For \(h\ge2\), also impose the full native first digit
\[
                \rho\equiv1+T\sum_j e_j S_j\bmod4,\qquad
                S_j=\zeta^j-\zeta^{-j}.                                   \tag{3}
\]
The remaining comparison is additive. Compute \(z=\tfrac12\log(\rho^2)\bmod2^h\) and impose \(\sum_j e_j\log\gamma_j=z\bmod2^h\). Any lift of \(\rho\bmod2^h\) determines its square modulo \(2^{h+1}\). The logarithm converges and is additive on \(1+2R_2\) by the formal power-series identity. Once (3) holds, the quotient is in \(1+4R_2\). For \(u\in4R_2\) all terms after \(u\) in \(\log(1+u)\) are in \(2^{v+1}R_2\) when \(u\in2^vR_2\), \(v\ge2\). Thus the logarithm detects the full congruence. The separate first digit also covers \(v_2(T)=1\). Series terms beyond \(2h+8\) vanish at the required precision, and an additional \(O(\log(h+2))\) working bits suffice for division by their indices. [Conrad, logarithm identities and local isometry, §8](https://kconrad.math.uconn.edu/blurbs/gradnumthy/infseriespadic.pdf#page=28)

Expansion gives
\[
                        \log\gamma_j=\sum_{q\ge1}(T^q/q)S_{qj}.              \tag{4}
\]
Its power-basis constant coefficient is zero and its coefficients at \(i,n-i\) agree for \(0<i<n/2\). Check these equalities on \(z\bmod2^h\). Use the basis \(S_i=\zeta^i+\zeta^{n-i}\), \(1\le i<n/2\), and \(\zeta^{n/2}\) for the last coordinate. In layer \(l=0,\ldots,k-1\) put \(b=2^l\), \(N=n/b\) and \(s=v_2(T)\). When \(N\ge4\), take the basis elements \(S_{bj}\) for odd \(1\le j<N/2\). When \(N=2\), take \(\zeta^{n/2}\). Exactly the indices \(q=bv\) with odd \(v\) contribute to this layer. Terms with \(n\mid q\) vanish.

Multiplying an index by an odd \(v\) is a signed permutation \(P_{l,v}\) on this basis. At the top, the sign is \(\chi_4(v)=(-1)^{(v-1)/2}\). The linear transformation of the layer in (4) is
\[
 \frac{T^b}{b}\,2^{[N=2]}\,M_l,\qquad
 M_l=\sum_{v\text{ odd}\ge1}\frac{T^{b(v-1)}}{v}P_{l,v}
      \equiv 1\bmod2 .
\]
The extra factor at the top comes from \(S_{n/2}=2\zeta^{n/2}\). The input to the transformation is the coefficient vector of \(\sum e_j S_{bj}\), with this factor two removed at the top. The scalar has valuation \(\nu_l=sb-l+[N=2]\). Require that the target layer be divisible by \(2^{\min(h,\nu_l)}\). If \(h>\nu_l\), divide by \(2^{\nu_l}\) and invert the odd scalar and \(M_l\) modulo \(2^{h-\nu_l}\). The matrix is invertible modulo two and its truncated entries are polynomial-bit quantities. This recovers a specified congruence for each individual input to the layer. A layer with \(h\le\nu_l\) has no further condition.

## Integer decoding with the ideal restrictions

Label a leaf \(j\) by the bounded integer \(\chi_4(j)e_j\), with its admissible values from (2). In layer \(l\) with \(N\ge4\), merge the current nodes \(j,N-j\), for each odd \(j<N/2\). If the respective signed totals are \(A,B\), the recovered coordinate constrains \(\chi_4(j)(A-B)\) and the parent total is \(A+B\). Indeed \(S_{b(N-j)}=S_{bj}\) at the current level, while \(S_{2^r b(N-j)}=-S_{2^r b j}\) at every deeper level \(r\ge1\), and \(\chi_4(N-j)=-\chi_4(j)\). Starting at the leaves proves the rule by induction. At the top \(S_{(n/2)j}=2\chi_4(j)\zeta^{n/2}\), so the final congruence tests the remaining total.

Condition (3) uses the same bottom-level differences. For \(4\mid T\), just check \(\rho=1\bmod4\). For \(T=2\bmod4\) and \(n\ge4\), all even-index coefficients of \(\rho-1\) must vanish modulo four, the paired odd coefficients must agree, and their halves specify the respective differences modulo two. For \(n=2\), (3) is simply \(\rho=1\bmod4\).

At each node store the possible integer totals and one predecessor for each. Combine all admissible pairs satisfying the recovered difference and first-digit constraints. Root acceptance reconstructs a complete exponent vector, and replacing existence by integer sums and products counts all solutions. Each total lies in \([-nL,nL]\). Direct combination costs \(O(n(nL+1)^2)\) table operations after the polynomial-bit linear algebra. Counts use \(O(n\log(2L+2))\) bits. Exact multiplication finally verifies the original ideal, local residue and profile. This searches all simultaneous signed choices in (1) regardless of how many individual choices pass (2).

## A partial last digit at arbitrary ramified precision

Write \(a=nh+r\), \(0<r<n\), so that \(\pi^aR_2=2^h\pi^rR_2\). First enforce the whole \(h\) digits. If \(h=0\), every generated phase equals one modulo \(\pi^a\), which directly decides the residue condition. For \(h\ge2\), choose any lift of the supplied target and compute \(z_*=\tfrac12\log(\rho^2)\bmod 2^{h+1}\). After (3), logarithmic comparison also detects \(\pi^a\): for \(v_\pi(u)\ge2n\) every term \(u^j/j,\ j\ge2\), has strictly higher \(\pi\)-valuation than \(u\).

At each layer let \(d_{lj}\) be its actual integer difference, or the root total. Choose canonical representatives \(r_{lj}\) of the required lower-digit input modulo \(2^{\max(h-\nu_l,0)}\), taking zero for modulus one. Apply the displayed layer transformations to these representatives and sum the results in the native basis to get \(z_0\bmod 2^{h+1}\). The whole-digit checks give \(z_0=z_*\bmod2^h\), even if these canonical representatives do not come from a common exponent vector. Because \(M_l\) and the odd scalar are the identity modulo two, the next contribution of every layer with \(\nu_l\le h\) is the bit
\[
                    c_{lj}=\frac{d_{lj}-r_{lj}}{2^{h-\nu_l}}\pmod2
\]
on its *original* basis element. Other layers contribute zero. The additional test equates the sum of these bit contributions with \((z_*-z_0)/2^h\bmod\pi^r\). For \(h=1\), directly use \((\rho-1)/2\) and (3) at the partial precision. Only the bottom-layer differences modulo two can then contribute, when \(T=2\bmod4\) and \(n\ge4\).

Perform this binary test in \(\mathbb F_2[X]/((1+X)^r)\), with \(X\) the reduction of \(\zeta\). Set \(Z=X+X^{-1}=X^{-1}(1+X)^2\). The top basis element \(X^{n/2}\) has constant term one at \(X=1\), while every other basis element vanishes there. This fixes its bit, subject to the availability and ordinary root constraints just derived. Subtract it. The polynomials \(Z^i\) for \(1\le 2i<r\) have distinct initial degrees \(2i\) in \(1+X\). Elimination gives the target coefficients in these powers or rejects if the residual is outside their span.

Write \(D_j(Z)=X^j+X^{-j}\) in characteristic two. The recurrence \(D_0=0,D_1=Z,D_{j+1}=ZD_j+D_{j-1}\) shows that \(D_j\) for odd \(j\) is monic of degree \(j\) with only odd powers. Layer \(l\), with \(b=2^l\) and \(M=n/(2b)\), contributes
\[
                   \sum_{j<M,\ j\ {\rm odd}}c_{lj}D_j(Z^b).
\]
Its powers have indices of 2-adic valuation exactly \(l\), so distinct layers have independent binary target polynomials. The layer condition is to match the first \(d=\min(M,\lceil r/(2b)\rceil)\) coefficients in \(W=Z^b\), i.e. equality modulo \(W^d\). Check zero target on each unavailable layer.

Each such prefix can be checked on the *same* combining tree. For a current index range of size \(M=2m\ge4\), pair \(j,M-j\), \(j<m\). In characteristic two,
\[
                 D_{M-j}(W)=D_j(W)+W^m D_{m-j}(W).
\]
This follows by multiplying \(D_m D_{m-j}\) and using \(D_m(W)=W^m\). If \(d\le m\), pass the bit \(c_j+c_{M-j}\) to the parent and keep the same required prefix. If \(d>m\), the lower polynomial is fully prescribed. Its expansion in the monic odd Dickson basis determines every \(c_j+c_{M-j}\) to test at this step. Shift the remaining target down by \(m\) powers, and pass \(c_{M-j}\), now labeled \(m-j\). This reflection merely exchanges which child supplies that bit at the next pair. More explicitly, maintain a single orientation per layer and level: the actual child index of a node \(j\) is either \(j\) or \(M-j\). The first case of the recursion gives ordinary orientation at the parent; the second gives reflected orientation, independent of which orientation arrived. A terminal prefix with \(d\le1\) imposes no condition, and at \(M=2,d=2\) the coefficient of \(W\) tests the last bit.

When a node forms its new difference it computes the new layer bit from that exact integer. It simultaneously tests and forwards one bit for each earlier layer still active. Hence a node has at most \(k=\log_2 n\) extra bits and at most \(n(2nL+1)\) states. Trying pairs of states gives polynomial time for the whole joint constraint, with reconstruction or counts as above.

When the precision exponent is supplied in binary with an explicit lift \(\rho=u/d_0\), clear an odd power-basis denominator \(d_0>0\). Every feasible product has denominator dividing \(H^{nL/2}\) and all its conjugates have absolute value one. The integral element \(d_0 H^{nL/2}(\Gamma(e)-\rho)\), when nonzero, has absolute norm at most \(((d_0+\|u\|_1)H^{nL/2})^n\). Divisibility by \(\pi^a\) forces \(2^a\) to divide this norm. Thus any integer exponent above the logarithm base two of that bound already tests exact equality. Truncate a larger input exponent to the first such threshold using safe integer bit lengths. The truncated precision is numerically polynomial in the written data.

## Applying the search to an order-two anchor

Suppose an \(R\)-stable lattice \(M\) contains an \(R\)-stable kernel \(K_0\) of index two, with \(C=M\setminus K_0\), squared coset minimum \(b<\mu(K_0)\), and acquired \(w_0\in C\). On \(Fw_0\) write \(I=\{z:z w_0\in M\}\). Then \(R\subseteq I\), and the kernel on this line is \(\pi I\), the unique index-two \(R\)-subideal. Thus \(1\in I\setminus\pi I\) gives \(v_\pi(I)=0\) in this chart. The search preserves primitiveness whenever the seed has that valuation.

There is also a polynomial search over all positive rational dilations \(c=u/v\le1\) of the anchor combined with these phases. Put \(I_0=I^{-1}\) and let \(d\) be the largest integer with \(I_0\bar I_0\subseteq dR\), read from a coefficient gcd. From \(c\Gamma(e)I_0\subseteq R\) follows \(c^2I_0\bar I_0\subseteq R\), hence \(v^2\mid d\) for coprime \(u,v\). Require both odd for this primitive target. For \(g_\ell=\operatorname{GM}(h_{w_0})(NI)^{2/n}\), the line's normalized squared determinant, ideal norms and AM–GM give \(d\le (NI)^{-2/n}\le G[w_0]/g_\ell\). Here \(b=\mu(M)\le\mu(M\cap Fw_0)\le n g_\ell\) by the ordinary Hermite bound. The compact anchor satisfies \(G[w_0]\le(1+4\Phi_D^2)b\), with \(D\) the ordinary input dimension. Thus \(d\le n(1+4\Phi_D^2)\) is numerically polynomial. Run (1) at \(y=c\) for the resulting polynomial set of coprime numerator-denominator pairs and return the least actual energy. Optional root-of-unity phases require only \(2n\) outer choices. [Compact anchor and its acquisition cost](COMPACT_ANCHOR_FOR_PRIMITIVE_COSETS.md)

For a named Hermitian profile other than the anchor's, the input needs a field seed of that profile. Integral profile realization with unrestricted phases generally involves allocating prime ideals and testing a prescribed generator. In the calculation above the switches are explicit principal phases and their odd prime-ideal supports are disjoint even when their rational prime supports coincide. Neither the input Gram nor a compact anchor currently supplies a shortest profile or proves that its required phase belongs to this generated subgroup. [Field realization and prescribed generators](NAMED_PROFILE_FIELD_REALIZATION.md) · [General generated phases and the rational-prime parameter](PHASE_PROFILE_SELECTION.md) · [Class-group allocation width](../../ALLOCATION_BRANCH_WIDTH.md)

## Finite arithmetic check

Take \(n=8,T=4\), \(j=1,3,5,7\), and exponent intervals \([-1,2],[-2,2],[-2,1],[0,3]\). These are genuine ideal restrictions with \(y=1\) and \(I=\prod_j(f_j)^{l_j}(f_{-j})^{-u_j}\), where the interval is \([l_j,u_j]\). The target from \(e=(2,-1,-2,2)\) has power-basis vector
\[
             (1649,720,2304,2228,3840,1780,3600,2832)\pmod {4096}.
\]
Direct negacyclic multiplication of all 320 products gives \(320,320,80,20,1,1,1\) preimages at \(h=1,2,3,4,7,12,17\), using the same product for the last precision. The layer algorithm gave these counts independently. As an additional check, direct products and the decoder agreed on 1,231 exact queries, including perturbed targets, for \(n=2,4,8,16\), \(T=2,4,6,12\) and the seven precisions above. For reproduction, the finite inverse of \(1-T\zeta^j\) is \(\sum_{v=0}^hT^v\zeta^{jv}\bmod2^h\).

For the same target at ramified exponents \(a=17,19,31,35,37\), the counts are \(320,160,20,10,5\). Across degrees \(n=2,4,8,16,32\), the four even \(T\) above and \(h=0,1,2,3,5,10\), comparisons at **every** \(0<r<n\) gave 6,840 matching counts on generated and perturbed targets. The independent reference groups the actual products by their native residues modulo \(2^h\) and by the next coefficient bit evaluated at \(X=1+Y\bmod Y^r\).
