# Reading integer norm coefficients on a physical energy shell

Let \(P=\{x\in\mathbb Z[X]/(X^n+1):x(\omega)=0\bmod p\}\), where \(n\ge4\) is dyadic and \(\omega\) has order \(2n\) at the prime \(p\). Write \(q(y)=\sum y_i^2\). For any \(1\le e\le B\), every word on the physical integer shell \(q(y)=e\) has a full, integer-valued autocorrelation \(h=y\bar y\). Its constant coefficient is \(e\), its coefficient at \(j\) is \(a_j=\sum_i y_i y_{i+j}\) with the anti-periodic convention, and
\[
 h=e+\sum_{j=1}^{n/2-1}a_j(X^j+X^{-j}).
\]
The \(2n\) signed rotations of any nonzero native word all have this same \(h\). This permits tests which retain the exact physical shell and read **integer coefficients** of \(h\) before knowing the norm or either factor.

## A scalar discrepancy for the native prime

Put \(c_i=\operatorname{center}_p(\omega^i)\), \(S(y)=\sum c_i y_i\), and \(R_e=\lfloor\sqrt{e\sum c_i^2}/p\rfloor\). Choose a positive auxiliary modulus \(M>2R_B\), coprime to \(p\). For each shell word let \(t\) be the centered representative of \(p^{-1}S(y)\bmod M\); discard it if \(|t|>R_e\). On the remaining words \(D=(S(y)-pt)/M\) is an integer. Here \(D=0\) holds precisely on the native words, all of which pass the range check by Cauchy–Schwarz. The same tests can also use a nonzero modular scaling of the \(c_i\) with the appropriate new bound. The unscaled row suffices for the replays.

Fix one lag \(1\le j<n/2\). The permutation \(i\mapsto i+j\bmod n\) consists of disjoint cycles. Traverse them one at a time, choosing actual integers \(y_i\) through energy \(B\). Keep the accumulated energy, signed sum of the visited lag edges, \(S\bmod M\), and the first and last digit of the current cycle. Close the last edge of each cycle with the prescribed wrap sign, then forget both boundary digits. Cauchy–Schwarz or \(2|uv|\le u^2+v^2\) bounds the absolute partial edge sum by \(B\), since each vertex is used at most twice. A state stores the raw integer moments \(S^a\) through \(2k\). A transition adds \(c_i y_i\) to \(S\), so the binomial theorem updates all moments in \(O((1+k)^2)\) integer operations. At the root translate by the known \(pt\) and divide by \(M\) in each power to obtain the exact \(D\)-moments in each \((e,a_j)\) bin.

This uses \(O((B+1)^3M)\) states per layer, \(O(\sqrt{B+1})\) choices per transition and \(n\) layers per lag. The cost for all lags is polynomial in \(n,B,M,k,\log p\), including when \(k\) is polynomial rather than polylogarithmic. The integer moments have polynomial bit size by \(|S|\le p\sqrt{nB}/2\) and the number of physical digit strings being at most \((2\lfloor\sqrt B\rfloor+1)^n\). Thus a large prime enters only through its bit length. This construction changes the source: each record is already on the exact physical shell, and the scalar discrepancy measures the remaining prime equality.

For every allowed bin compute the minimum of \(\sum P(D)^2\) over polynomials of degree at most \(k\) satisfying \(P(0)=1\). This is rational least squares on the moment Gram. One can eliminate dependent nonconstant powers first, then subtract the squared projection of the constant onto their span. If the resulting upper bound on the count at \(D=0\) is less than \(2n\), discard that integer lag. Every feasible norm retains all its coordinates, even when different lag tests use different optimizing polynomials.

## Exact completion and costs

At grade \(e\), the lists for the independent coordinates \(a_j\) describe a finite Cartesian product. When its size is affordable, check the compulsory congruence
\[
                 e+\sum_j a_j(\omega^j+\omega^{-j})=0\bmod p.
\]
An empty output certifies an empty grade. Candidate profiles can be handed to a separately priced norm realization procedure. Alternatively, choose a lag where the union of its surviving bins over the candidate profiles has the smallest **computed physical count before the native equality**. If that count is affordable, unwind all its paths and directly test \(S(y)\bmod p\). Transition histories, or prefix recomputation with counts, cost polynomial overhead per returned word. Every native word at that grade is recovered. Each enumerated branch and false path counts toward the total. The coordinate-product and path-count bounds are not guaranteed by the single-lag transfer. A large bin or an inconclusive grade cannot be declared empty.

There is an additional terminal rule when a surviving physical bin itself has too many records to unwind. For a written degree bound \(k\), price moments through \(2k+2\). If a monic polynomial \(A\) of degree at most \(k\) has zero squared price, it vanishes at every actual discrepancy value in that bin. The least such polynomial, recovered from the moment Gram, is the product over its distinct discrepancy values. A missing zero root proves the bin empty of native words. When zero is a root, \(P(T)=A(T)/(T A'(0))\) selects exactly the native words, so its squared price is their exact count. One can descend to a witness by fixing physical digits in sequence and repricing the same polynomial. These pins only restrict existing site alphabets in the cycle transfer. More generally a positive price of \((1-D^2)P(D)^2\) already gives a witness by the same prefix descent. This can price an exponentially populated physical bin with polynomially many distinct discrepancies at polynomial cost; its count before the native test need not be small.

For \(n=8,p=337,\omega=191,B=6,M=11,k=2\), the native norm congruence excludes every candidate through grade five. At six it keeps one of 294 coordinate tuples, \((-2,0,1)\). Lag three's surviving bin contains 86 physical words after the small-modulus carry test. The original prime check gives 16 minima. For \(n=16,p=1153,\omega=194,B=4,M=97,k=2\), there are no norm candidates through three and three of 2,916 survive at grade four. The chosen lag-six bins contain 384 physical records with 32 verified minima. All have norm coordinates \((1,0,-1,-1,-1,-1,-1)\). The two moduli were selected after comparisons on these fixtures. The optional audit enumerates the independent physical balls to check every stored conditional moment, the returned words and the lower-grade exclusions. [Cycle transfer and witness replay](../code/experiments/capped_norm_lags.py)

## Joining lists from split auxiliary primes

A second query replaces the integer lag state by two additive residues at a small split prime \(\ell\). Pick \(\theta\) of order \(2n\) modulo \(\ell\). Track \(y(\theta),y(\theta^{-1})\bmod\ell\) and bin at their product. This prices the same moment bound on every possible \(\ell\)-value of \(h\), without naming \(h\). The transfer needs \(O((B+1)M\ell^2)\) states per layer. Rotation multiplicity leaves an input-derived list \(S_{\mathfrak q}\) at the corresponding degree-one prime of the real subfield \(F=\mathbb Q(X+X^{-1})\). Different such primes may lie over one rational prime. A known singleton zero at the native real prime can also be used.

These lists can be joined without multiplying their cardinalities. Write \(d=n/2\), \(H=nB\) and let \(\mathfrak q\) run over distinct chosen primes with nonempty lists of size \(s_{\mathfrak q}\). All archimedean conjugates of a true \(h\) have absolute value at most \(H\). For an integer degree bound \(D_0\) and multiplicities \(m_{\mathfrak q}\le D_0\), form the integral module of polynomials \(A(T)\in O_F[T]\), degree less than \(D_0\), satisfying, for each lifted list value \(b\),
\[
 A^{[i]}(b)=0\bmod\mathfrak q^{m_{\mathfrak q}-i},\qquad
            0\le i<m_{\mathfrak q}.
\]
The superscript denotes the Hasse derivative. These are integral linear congruences, computed by HNF or by Hensel evaluation at the split root. Their combined index is at most \(\prod_{\mathfrak q}(N\mathfrak q)^{s_{\mathfrak q}\binom{m_{\mathfrak q}+1}{2}}\). If \(h\) matches every list then \(\prod_{\mathfrak q}\mathfrak q^{m_{\mathfrak q}}\mid(A(h))\) by Taylor expansion.

Use the integral basis \(1,X^i+X^{-i}\), \(1\le i<d\), of \(O_F\); it follows from the integral real generator \(X+X^{-1}\) and the monic Chebyshev change of basis. Bound each embedded basis vector by two. Scale the coefficient block of \(T^j\) by \(H^j\) and run exact LLL in dimension \(dD_0\). For its first polynomial the bound \(|\sigma A(h)|\le 2\sqrt{dD_0}\,\|\mathrm{LLL}_1\|\) holds at every embedding. The scaled lattice determinant is bounded by the index above times \(H^{dD_0(D_0-1)/2}\). LLL and the ideal norm therefore force \(A(h)=0\) if
\[
 \sum_{\mathfrak q}\left(m_{\mathfrak q}
       -\frac{s_{\mathfrak q}m_{\mathfrak q}(m_{\mathfrak q}+1)}{2D_0}\right)
        \log N\mathfrak q
 >
 d\log(2\sqrt{dD_0})+\frac{d(dD_0-1)}4\log2+
                     \frac{d(D_0-1)}2\log H .
\]
Factor \(A\) over \(F\) and verify candidate roots in every list. This gives at most \(D_0-1\) full norm candidates. For instance \(D_0\ge4\max s_{\mathfrak q}\), \(m_{\mathfrak q}=\lfloor D_0/s_{\mathfrak q}\rfloor\) gives coefficient at least \(D_0/(4s_{\mathfrak q})\) on the left. List sizes, the exact inequality, LLL, factoring and all final checks are charged. For polynomially bounded numerical auxiliary primes the interpolation degree can itself be polynomial. There is no established assurance of sufficient accumulated precision on all dense native inputs.


## Further exact selectors

Joint measurements on sibling lags narrow the set of physical norm profiles. A separated pair of lag lists can also recover the physical digits directly. [Conductor lag tree and paired-digit recovery](CONDUCTOR_LAG_TREE.md)

One lower-field module records the ideal divisibility of all lanes. Carrying its relative Gram matrix with a known native reference detects a shorter vector in the saturated span and eliminates the corresponding trial at the first shell. [Collective lane content](COLLECTIVE_LANE_CONTENT.md)

Relative Fourier recurrences can discover a previously unknown auxiliary prime from a short physical prefix. The degree-128 replay uses this prime to complete a shortest word and checks every smaller grade independently. [Relative Prony prime discovery](RELATIVE_PRONY_PRIME_DISCOVERY.md)

For any specified low-degree polynomial remainder, integral and real suffix tests give an exact physical optimizer whose state count is independent of the target height. [Algebraic remainder fibers](ALGEBRAIC_REMAINDER_FIBERS.md)
