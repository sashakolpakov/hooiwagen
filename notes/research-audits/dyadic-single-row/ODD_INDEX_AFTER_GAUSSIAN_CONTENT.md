# Exact short vectors after removing quadratic content

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge2\) dyadic, and let \(L_0\subset R^r\) be a full-rank integral \(R\)-module given in coefficient coordinates. Use the sum of the ordinary squared coefficient norms, and let \(\beta\) denote the input bit length. For fixed \(r\) there is an input test under which deterministic exact SVP costs \((nm)^{O_r(1)}\operatorname{poly}(\beta)\), where \(m\) is the **remaining odd index** below. In particular \(m\le 2^{O(\log^2 n)}\) gives strict quasipolynomial time at arbitrary binary input heights. The test always passes at rank one. The homogeneous search can also use a smaller measured odd group attached to one orbit. For arbitrary coupled tracks a second exact algorithm solves SVP and affine CVP in time \(O(rnM^2)\operatorname{poly}(\beta)\), where the measured index \(M\) counts both odd and dyadic coupling left after taking the product of the projected dyadic ideals.

## Compute the scalar contents and the dyadic part

Put \(i=X^{n/2}\). In each written track take the Gaussian gcd \(g_a\) of all Gaussian coefficients of the supplied basis words, writing \(R=\bigoplus_{j<n/2}X^j\mathbb Z[i]\). Full rank makes each gcd nonzero. Divide that track by \(g_a\) and call the resulting integral module \(L\). These Euclidean divisions and integer normal forms take polynomial bit time. In normalized coordinates the physical squared grade is exactly
\[
              q(z)=\sum_{a=1}^r b_a q_0(z_a),\qquad
              b_a=g_a\bar g_a,\qquad b=\min_a b_a .
\]
The equality follows from \(q_0(v)=\operatorname{Tr}(v\bar v)/n\). Additional scalar contents of constant archimedean modulus can be removed in the same way, multiplying their squared scale into \(b_a\).

Compute \(D=[R^r:L]\), its odd part \(m\), and the integral preimage \(P=\{z\in R^r:mz\in L\}\) by HNF. Then \(P/L\) is exactly the odd-primary subgroup of \(R^r/L\), so \([P:L]=m\) and \(P\) has 2-power index in \(R^r\). Each coordinate projection \(P_a\) is a full ideal of 2-power index and therefore is \(\pi^{v_a}R\), where \(\pi=1-X\) and \(v_a=\log_2[R:P_a]\). Check \(P=\bigoplus_a P_a\) by the indices or HNF. After Gaussian gcd division \(v_a<n/2\), since \(\pi^{n/2}R=(1-i)R\) and containment would contradict Gaussian primitivity in that track. Subsequent integral scalar divisions cannot create a previously removed common Gaussian divisor. At \(n=1\) use ordinary fixed-dimensional SVP or CVP.

For all \(v\ge0\),
\[
                  \mu(\pi^v R)=2^{\lceil2v/n\rceil},
        \qquad w=(1-i)^{\lceil2v/n\rceil}\text{ attains it}.
\]
Remove \(\lfloor2v/n\rfloor\) powers of \(1-i\), each halving the squared grade. The remainder \(t\) satisfies \(0\le t<n/2\). It has minimum one at \(t=0\); at \(t>0\), parity excludes a single signed monomial and \(1-i\) has cost two. Thus a separated \(P\) has actual minimum \(\lambda=\min_a b_a2^{\lceil2v_a/n\rceil}\le2b\). If \(m=1\), the indicated one-track word on a minimizing track, multiplied by the removed contents, is already a physical shortest word. [Ramified minimum formula](IDENTITY_PREFIX_AND_REMAINING_CONGRUENCE.md#one-track) · [Earlier exact ramified decoding](../../../manuscripts/dyadic-decoding/ramified.tex)

## An effective odd index and a small support search

Choose such a one-track word \(u\) in normalized \(P\). Its \(n\) rotations \(X^j u\), \(0\le j<n\), are orthogonal of physical squared length \(\lambda\), because \(u_a\bar u_a\) is rational. Use
\[
                m_u=[Ru:Ru\cap L]=|(Ru+L)/L|\mid m .
\]
HNF on the \(n\) rotations and the supplied basis gives this index; different eligible anchors can be compared. Suppose \(t\le n/2\) is the first positive integer for which \(\binom nt>m_u\). Two distinct \(t\)-subset sums have the same label modulo \(L\). Their nonzero difference gives \(\mu(L,q)\le 2t\lambda\le4tb\). The algorithm needs the bound, not the colliding sums. Every shortest normalized word consequently has integral coefficient one-norm at most \(4t\), since \(|c|\le c^2\) for integer \(c\).

Enumerate the nonnegative weak compositions of total at most \(4t\) on the \(2rn\) signed symbols, form each word, and check nonzeroness, HNF membership and exact physical grade. This returns a shortest vector and charges every rejection or duplicate. There are \(\binom{2rn+4t}{4t}\) trials. Minimality of \(t\) gives
\[
       (n/t)^t\le\binom nt\le n\binom n{t-1}\le n m_u .
\]
As \(n/t\ge2\), the trial count is \((nm_u)^{O_r(1)}\). If no such \(t\) exists, then \(m_u\ge\binom n{n/2}\ge2^n/(n+1)\). Deterministic ordinary SVP in dimension \(rn\) costs \(2^{O(rn)}\operatorname{poly}(\beta)\), within the same bound. It may use the original integral physical lattice. [Micciancio and Voulgaris](https://doi.org/10.1137/100811970)

There is a version when \(P\) couples the tracks. For any supplied nonzero \(u\in P\) of physical grade at most \(Cb\), its \(n\) rotations are rationally independent: a nonzero component of \(u\) is invertible in the field. For each \(t\)-subset, averaging over independent signs gives a signing of grade at most \(tCb\). The chosen sums for distinct supports are distinct, and a collision modulo \(L\) gives a nonzero difference of grade at most \(4tCb\). The same search with radius \(\lfloor4tC\rfloor\) in coefficient one-norm costs \((nm_u)^{O_r(1+C)}\operatorname{poly}(\beta)\) for \(C\ge1\), again with the ordinary fallback. A fixed-\(C\) anchor can be acquired by directly searching coefficient one-norm at most \(\lfloor C\rfloor\) in \(P\) and checking **physical** grade. The bound uses its scale relative to the lightest track. Coordinate normalization alone places no such bound on a coupled \(P\).

## An explicit witness with arbitrary products over 3 and 5 modulo 8

For \(n\ge4\) one can additionally strip content over \(S=\mathbb Z[\sqrt{-2}]\) factor-free. Put \(t=X^{n/4}\) and \(\theta=t+t^3\), so \(\theta^2=-2\), \(t^2=1+\theta t\), and \(t^3=\theta-t\). Thus \(X^j\{1,t\}\), \(0\le j<n/4\), is an integral \(S\)-basis of \(R\), by these identities and the ranks. Take each track's gcd over \(S\) in this basis after the Gaussian division. The norm \(a^2+2b^2\) is Euclidean: nearest-integer rounding in both coordinates leaves norm at most \(3/4<1\). Multiplication by the gcd scales squared physical norm by its rational norm. Preserve the product of both extracted scalars to recover physical words.

If \(p\equiv5\bmod8\), it splits in \(\mathbb Z[i]\); if \(p\equiv3\bmod8\), it splits in \(S\). In both cases its order modulo \(2n\) is \(n/2\), since \(v_2(p^2-1)=3\) and successive squaring increases that valuation by one. A prime generator in the indicated quadratic ring has rational norm \(p\) and its extended principal ideal has norm \(p^{n/2}\). It therefore equals the single prime above that chosen quadratic prime in \(R\). Hence for a unary integral ideal supported on 2 and these two odd congruence classes, the two gcds remove every odd factor with arbitrary multiplicity. This is a factor-free direct generator-and-ramified-witness construction at polynomial written cost. The single-prime descent is due to earlier work. The manuscript's general product decoder already covers a larger set of mixed-prime supports, including fractional ideals. [Pan and Cui descent comparison](../../../manuscripts/dyadic-decoding/descent.tex) · [Earlier mixed-prime algorithm and scope](../../../manuscripts/dyadic-decoding/ideal-introduction.tex)

## A parity tree with any residual coupling and an affine target

Keep the dyadic projection ideals above and put \(P_0=\bigoplus_a\pi^{v_a}R\), even if \(P\) is smaller. Compute \(G=P_0/L\), \(M=|G|\), and the quotient homomorphism \(\chi:P_0\longrightarrow G\) by Smith form. Thus \(M=m[P_0:P]\). In a separated instance \(M=m\). In each track, membership in \(P_0\) is its parity code \(C_{n,v_a}=(1+X)^{v_a}\mathbb F_2[X]/(X^n+1)\), since \(2R\subseteq\pi^{v_a}R\).

At length \(2N\) write the parity word as \(a+X^Nb=(a+b)+(1+X)^Nb\). For \(v\le N\), merge position pairs by XOR and require their output word in \(C_{N,v}\). For \(v>N\), merge only equal parities and require their common word in \(C_{N,v-N}\). At length one exponent zero allows either bit and exponent one requires zero. This gives a binary tree on each track. A locally feasible integer word with zero output bit, padded by zeros on all other sites and tracks, belongs to \(P_0\). Indeed zeros propagate up every ancestor. The binary recursion and its earlier use with a unary basis trellis are in the [ramified decoder](../../../manuscripts/dyadic-decoding/ramified.tex).

At each node \(I\) fix one locally feasible integral reference \(a_I(b)\) for each outgoing bit \(b\). Leaves use \(0,1\), XOR uses child bits \((b,0)\), and equality uses \((b,b)\). Store the minimum cost and a backpointer for each bit and label \(\chi(z-a_I(b))\) of the zero-padded difference. This label exists because the two local words have the same bit and the parity constraints are linear. At a leaf \(z=b+2t\), its label is \(t\chi(2e_i)\). Enumerating the order of this element prices every attained label by nearest-integer rounding on a single arithmetic progression, with physical weight \(b_a\) and an arbitrary rational coordinate target. Keep separate flags for zero and nonzero if needed, checking the next nearest points when the cheapest representative is zero.

At a node add the two child labels and the precomputed correction \(\chi(a_{I_1}(b_1)+a_{I_2}(b_2)-a_I(b))\), embedding each reference at its sites. The correction has output zero and belongs to \(P_0\). Add costs, take minima within each state, and OR the nonzero flags. At each track root keep only the permitted root bits, then add \(\chi(a_I(b))\) to the label, since this reference itself now lies in \(P_0\). Finally join the tracks, selecting label zero for \(L\) or a named label for a coset in \(P_0/L\). Backtracking returns an attaining word. An arbitrary given translate of \(L_0\) is removed from the target before dividing by the extracted scalars and is restored on output. For homogeneous SVP select the nonzero flag.

The \(O(rn)\) joins cost \(O(rnM^2)\operatorname{poly}(\beta)\) in total, including every unsuccessful label pair. Thus the same quasipolynomial bound applies to arbitrary even and odd coupling with \(M\le2^{O(\log^2 n)}\), for both SVP and affine CVP. A large coupling index remains outside this guarantee. The earlier orbit bound can instead succeed when \(m_u\) is small and a cheap anchor in \(P\) is available.
