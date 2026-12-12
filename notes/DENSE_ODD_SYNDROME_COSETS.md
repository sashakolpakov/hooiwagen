# Freely completable bits below a dyadic ideal minimum

In \(R=\mathbb Z[X]/(X^n+1)\), \(n\) dyadic, use the coefficient squared norm \(q\). For \(p\equiv1\bmod 2n\) prime and \(\omega\) of order \(2n\), let \(S(f)_j=f(\omega^{2j-1})\bmod p\), \(1\le j\le k\), and \(I=\ker S\). Assume \(p>2k\). Distinct integral words of Lee weight at most \(k\) have distinct syndromes, and the homogeneous squared minimum of \(I\) is at least \(2k+1\). [Berlekamp decoding and its integral minimum bound](NEGACYCLIC_LEE_GRAPH.md)

Choose a uniform binary word of weight \(h\), \(k<h\le2k\), and use its syndrome \(c\). With probability at least \(1/2\), its fiber \(F_c\) among the weight-\(h\) words has size at least
\[
                 H=\binom nh/(2p^k).
\]
Indeed all smaller fibers together contain fewer than half the words. If \(\sum_{j=0}^{d-1}\binom nj<H\), there is a set of \(d\) physical coordinates on which **every binary assignment** extends to a member of this same fiber. This is the Sauer–Shelah lemma applied to the supports. The coordinate projection is thus a coset-local-density map with radius \(\sqrt h<\lambda_1(I)\). The counting proof samples the center efficiently but only proves existence of the coordinate map. [Sauer's theorem](https://doi.org/10.1016/0097-3165(72)90019-2) · [Coset-local-density formulation](https://drops.dagstuhl.de/storage/00lipics/lipics-vol386-mfcs2026/html/LIPIcs.MFCS.2026.66/LIPIcs.MFCS.2026.66.html)

For example, given \(p\le n^{2-\varepsilon}\) for fixed \(0<\varepsilon<1\), choose \(k=\lfloor n^\delta\rfloor\) for fixed \(0<\delta<\varepsilon/4\) and \(h=2k\). Since \(\log\binom nh=h\log(n/k)+O(k)\), \(H\ge n^{\Omega_\varepsilon(k)}\) and one can take \(d=\Omega_\varepsilon(k)\). The squared radius \(2k\) is below the certified minimum by one. Taking \(h=\lfloor(2-\varepsilon/4)k\rfloor\) also gives \(d=\Omega_\varepsilon(k)\) and a fixed relative gap below \(2k+1\). Existence of these split primes for infinitely many dyadic \(n\) is an additional hypothesis. The finite bounds apply directly to each supplied prime.

The single-check random graph construction gives many representatives through \((1+o(1))\mu\). At its certified kernel cutoff \(u=(1-1/\sqrt{\log n})k+O(1)\) and prime size \(p\asymp(n/k)^k\), a uniformly chosen syndrome has expected binary count through \(u\) of at most \(p^{-1}\sum_{j\le u}\binom nj=\exp(-\Omega(k\sqrt{\log n}))\). The odd-check minimum bound above gives a strict gap independently of the center. [Single-check threshold and moments](NEAR_MINIMUM_GRAPH_TRELLIS.md)

## Excluding two nonzero tag coefficients

In the rank-two module \(S(x)=S(y)c\) (componentwise multiplication) use energy \(q(x)+M q(y)\). Choose an integer \(M\) with \(h<2M\) and \(h+M\le2k\), and test through \(B=h+M\). The pure kernel \(y=0\) is excluded by the minimum bound. Every affordable tag has \(q(y)=1\) or \(2\), since \(B<3M\).

A tag of squared length two has two distinct signed unit coefficients. Its value at every primitive \(2n\)-th root is nonzero: cancellation would make two distinct powers with exponents in \([0,n-1]\) agree up to sign. Consequently a choice of this \(y\) and a residual \(x\) of squared length at most \(h-M\) specifies a unique candidate bad syndrome \(c=S(x)/S(y)\). There are at most \(4\binom n2 A_n(h-M)\) of them, where
\[
 A_n(r)=\sum_{j=0}^{\min(n,r)}2^j\binom nj\binom rj
\]
counts the whole integral Lee ball and bounds the squared-Euclidean ball above.

For any \(c\), \(|F_c|\binom hk\le\binom n{h-k}\). In each binary support mark \(h-k\) positions. Given the marked set and \(c\), the \(k\) remaining units are uniquely determined by their residual syndrome. Thus the probability of any one \(c\) in the sampling distribution is at most \(1/\binom{n-h+k}{k}\). The probability that the sampled center has an affordable two-unit tag is at most
\[
              P_{\rm bad}=\frac{4\binom n2 A_n(h-M)}{\binom{n-h+k}{k}} .
\]
With probability at least \(1/2-P_{\rm bad}\), both the density conclusion above and exclusion of all two-unit tags hold. A monomial tag rotates to \(y=1\), preserving energy. The sampled word supplies an incumbent through \(B\). The graph therefore has exact squared minimum \(M+\min_{S(x)=c}q(x)\), and every minimizer arises from this coset by signed rotation. This identifies the optimization problem even when decoding the closest word takes additional work.

For a fixed \(0<\varepsilon<1/3\) and supplied split \(p\le n^{4/3-\varepsilon}\), take \(h/k\to 4/3-\varepsilon/2\), \(M=\lfloor h/2\rfloor+1\), and \(k=\lfloor n^\delta\rfloor\) with sufficiently small fixed \(\delta>0\). Then \(h+M\le2k\), \(H=n^{\Omega_\varepsilon(k)}\) and \(P_{\rm bad}=n^{-\Omega(k)}\), since \(h-M\le(2/3+o(1))k\) and \(\log A_n(r)\le r\log(n/k)+O(k)\) for \(r=\Theta(k)\). This gives freely completable bits in a graph coset beyond the unique-Lee-decoding radius. The statements do not supply an SVP hardness reduction or settle the split-prime hypothesis.

## Exact examples

* At \(n=128,p=257,\omega=3,k=2\), \(c=(40,137)\) has exactly 169 binary representatives of weight four, below the kernel lower bound five. The four patterns \(00,01,10,11\) on coordinates \(0,1\) occur, respectively, on the supports \((100,101,103,125),(1,53,74,108),(0,81,101,112),(0,1,2,3)\).
* For the same \(n,p,\omega\), take \(k=4,h=5,M=3,c=(76,6,64,146)\). Binary representatives include \((13,66,111,117,118)\) and \((1,22,26,82,122)\). Splitting the Lee ball into two radius-two balls excludes every word of Lee weight at most four in this coset. All 32,512 two-unit tags fail the residual squared-length-two test. Splitting the five signed positions into a triple and a pair finds exactly four closest words in the coset. The graph's exact minimum is eight and its 1,024 minimizers are their signed rotations with monomial tags.
* At \(n=32768,p=65537,k=32,h=62\), the counting bounds give \(2^{132}\) binary representatives and at least eleven freely completable coordinates with probability at least \(1/2\). At \(n=2^{40},p=6n+1,k=40,h=51,M=27\), they give \(2^{115}\) representatives, at least three freely completable coordinates and \(P_{\rm bad}<2^{-454}\). These two evaluations are integer inequalities and primality certificates. The first two examples enumerate physical words and tags. [Exact Python replay](../code/experiments/dense_odd_syndrome_cosets.py)
