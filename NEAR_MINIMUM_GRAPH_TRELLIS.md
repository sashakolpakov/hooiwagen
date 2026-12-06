# Many distinguishable short completions at \(1+o(1)\) times the minimum

Fix \(0<\delta<1\), put \(k=\lfloor n^\delta\rfloor\) for growing dyadic \(n\), and let \(R=\mathbb Z[X]/(X^n+1)\). Choose a fixed partition \(U,V\) of its \(n\) coefficient positions, both of size at least \(n/3\). For a split prime \(p\), a root \(\omega\) of order \(2n\) and \(c\in\mathbb F_p\), equip the rank-two module
\[
 L_{p,c}=\{(f,g)\in R^2:f(\omega)=c\,g(\omega)\bmod p\}
\]
with the ordinary coefficient squared norm \(q\). Write \(\mu=\min_{0\ne z\in L_{p,c}}q(z)\).

**Theorem.** Put \(Q=(n/k)^k\). Choose \(p\) uniformly among primes \(p\equiv1\bmod 2n\) in \([Q,2Q]\), use any predetermined choice of \(\omega\) for each prime, and choose \(c\) uniformly. With probability \(\Omega_\delta(1/(n^2\log n))\) the following hold together.

* \(\mu=(1+o(1))k\), and the squared determinant scale is \(p^{1/n}=1+o(1)\).
* At one integer energy \(B\le(1+o(1))\mu\), there are \(\exp(\Omega_\delta(k(\log n)^{2/3}))\) words of the form \((f,1)\) in \(L_{p,c}\). They have pairwise distinct first-part syndromes on \(U\), and pairwise distinct second-part syndromes on \(V\).
* Every mismatched combination of their first and second parts still has energy \(B\) and violates the original congruence. Thus every exact nondeterministic coefficient trellis recognizing all native words through \(B\) needs at least that many states at the prescribed cut. A shared state would permit splicing the two accepting paths.

The variable \(f\) is split at \(U,V\). The positions of the fixed second component \(g=1\) may be assigned to the two sides arbitrarily. In particular each paired coefficient \((f_j,g_j)\) may be read as one site. In every fixed serial order of all \(2n\) scalar coordinates, the cut after half of the first-lane coefficients have appeared meets the hypothesis. Every fixed binary coefficient tree also has such an edge. Descend from the root through a child containing more than \(2n/3\) first-lane positions while one exists. At the stopping node a child contains between \(n/3\) and \(2n/3\) of them. The distributional assertion is for a fixed cut and root-selection rule. The rank-one theorem gives simultaneous coverage of all balanced partitions at the larger cap \((2+o(1))\mu\). Neither state bound settles the complexity of returning one exact minimizer. [Rank-one state bound and resultant estimates](LIVE_SPLIT_PRIME_TRELLIS.md)

## The lower bound for the minimum

Siegel–Walfisz supplies \(\gg_\delta Q/(n\log Q)\) admissible primes. If a specified nonzero polynomial \(v\) of degree below \(n\) and squared norm \(O(k)\) vanishes at any primitive root modulo \(p\), then \(p\) divides the nonzero resultant \(D(v)=\operatorname{Res}(X^n+1,v)\). The AM–GM and Parseval bound \(\log |D(v)|\le(n/2)\log q(v)\) allows at most \(O(n\log n/\log Q)\) divisors in the interval. The probability of any such vanishing is at most \(C_\delta n^2\log n/Q\). [Siegel–Walfisz theorem, Theorem 12.1](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=129)

For any fixed nonzero pair \((f,g)\) of energy \(O(k)\) with \(g\ne0\), away from the exceptional primes for \(g\) there is exactly one accepting \(c\). If \(g=0\), acceptance requires an exceptional prime for \(f\). The preceding probability bound, with an additional \(1/Q\), suffices in both cases.

Set \(u=\lfloor(1-1/\sqrt{\log n})k\rfloor\). The number of pairs of energy at most \(u\) is at most \(2^u\binom{2n+u}{u}\) by bounding their \(\ell_1\) norms and counting unsigned multiplicities and signs. The logarithm of this number is at most \(u\log(n/k)+O(k)\). A union bound gives
\[
       \Pr(\mu\le u)\le\exp(-\Omega_\delta(k\sqrt{\log n})).
\]

## Counting words whose partial labels are distinct

Take \(\eta=(\log n)^{-1/3}\) and \(s=\lfloor(1+\eta)k/2\rfloor\). Allow binary words of weight exactly \(s\) on each side. The two sets have sizes \(T_U=\binom{|U|}s\), \(T_V=\binom{|V|}s\), with \(N=T_UT_V\). The estimates
\[
 \log T_i=s\log(n/k)+O_\delta(k),\qquad
 N/Q=\exp\big(\Omega_\delta(k(\log n)^{2/3})\big)
\]
are uniform for the stated side sizes. In particular \(T_i<Q^{3/4}\) for large \(n\).

For each \(p,\omega\), keep one word per syndrome on each side, producing label sets \(A,D\). Neither selection uses \(c\). The difference of any two distinct candidate words on a side is a nonzero polynomial of squared norm at most \(2s\). Thus \(\mathbb E_p(T_i-|\operatorname{image}_i|)\le C_\delta T_i^2 n^2\log n/Q=o(T_i)\). Using \((1-x)(1-y)\ge1-x-y\) for the relative losses gives \(\mathbb E_p|A||D|\ge(1-o(1))N\).

Let \(Z\) count the retained pairs \(a+d=c\). Averaging over \(c\) conditional on \(p\) gives \(\mathbb E Z\ge(1-o(1))N/(2Q)\). For the second moment, use the larger count with every original word retained. Two distinct full binary words \(f,f'\) of weight \(2s\) map to the same \(c\) only if \(p\) first divides \(D(f-f')\), after which \(c\) has probability \(1/p\). Their nonzero signed difference has squared norm at most \(4s\). It follows that
\[
       \mathbb E Z^2\le N/Q+C_\delta n^2\log n\,(N/Q)^2 .
\]
Paley–Zygmund now gives \(\Pr(Z\ge N/(5Q))=\Omega_\delta(1/(n^2\log n))\). Subtracting the above bound for \(\mu\le u\) preserves this probability order. On the joint event, the matched words have energy \(B=2s+1\), so \(u<\mu\le B\) and \(B/\mu\le1+O_\delta((\log n)^{-1/3})\). The index of \(L_{p,c}\) in \(\mathbb Z^{2n}\) is \(p\), since the defining map is onto.

Within a fixed fiber \(a+d=c\), distinct pairs have distinct \(a\) and distinct \(d\). Every cross-splice has the same two weights and still has \(g=1\), whereas its syndrome differs from \(c\). The resulting identity submatrix certifies the state bound.

There is a smaller cap if an \(\exp(\Omega_\delta(k))\) state lower bound suffices. Set \(L_0=\log(n/k)\), \(u=\lfloor(1-8/L_0)k\rfloor\), and \(s=\lfloor(1+8/L_0)k/2\rfloor\). For sufficiently large \(n\), the log of the union-bound count of short pairs is at most \(u(L_0+4)\le kL_0-4k\), by \(\binom{2n+u}{u}\le[e(2n+u)/u]^u\). Since both sides have at least \(n/3\) positions and \(s\le k\), \(\log N\ge 2s(L_0-\log 3)\ge kL_0+5k\) for large \(n\). Each side still has fewer than \(Q^{3/4}\) words. Thus the same second moment proof gives at least \(\exp(\Omega(k))\) distinguishable completions with the same inverse-polynomial success probability. The common squared length through which an exact membership trellis requires these states now satisfies \(B/\mu\le(2s+1)/u=1+O_\delta(1/\log n)\).
