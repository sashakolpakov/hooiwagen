# A quasipolynomial reduction near the critical prime exponent

It suffices that, for some fixed B and every sufficiently large source size s, a dyadic degree and prime satisfy

    log₂ n ≤ (log₂(s+2))^B,    p ≡ ±1 mod 2n,    p ≤ n^(√2)/(s+2)^100000.

Under this hypothesis a bounded-error quantum quasipolynomial exact-SVP algorithm, even for ordinary scalar graphs with modulus equal to degree, would put NP in bounded-error quantum quasipolynomial time. This is a quasipolynomial-time reduction. The [fixed-margin theorem](TWO_SIDED_BLOCK_FLOOR.md) gives polynomial-time preprocessing when the degree is polynomial. The factor written in terms of source size here can be a vanishing loss in the exponent of the degree.

Only even tags of squared norm two require a vanishing margin. They are signed pairs at distinct sites and never vanish at a primitive odd check, since distinct sites are different even up to sign. For tags of squared norm at least four there are at most (2n+1)^(d−3a) possible residuals if d−3a≥0, and none otherwise. Use the sparse-tag lemma with a **fixed** zero-fraction bound 1/4. Relative to the norm-two margin A(1+c)/2−(1−c), the remaining grades gain at least

    2c − A(1+c)/8 > 1/3 − 1.42·1.68/8 > 0.03,

where A=log_n p and 1/6<c<0.68. Only grades four and six remain affordable. The sparse-tag convergence threshold can be enormous, but it is independent of the approach to √2.

Put S=ceil(log₂(s+2)), J=log₂ n, w=10000 S/J, γ=w/1000 and A'=ceil(log₂ p)/J. Search the two prime progressions using the rational test (A'+w)²≤2. Every admissible pair in the displayed hypothesis passes this test for sufficiently large s. An accepted pair has A≤√2−w and 0≤A'−A≤1/J. Search up to the first successful degree takes quasipolynomial time under the hypothesis. Interleaving exhaustive solution of the source handles any finite exceptional sizes.

Take d the least dyadic integer at least s/γ. Compute c as the rational midpoint of (2−A')/(2+A') and 3−2A'. Since J≤S^O(1) through the first admissible pair, eventually log₂ d≤2S and log_n d≤γ/5. Also wd≥1000s, 1/J=o(w) and 1/d=o(w). At the true A the price interval has width 2(2−A²)/(2+A)>1.5w. Computing at A' changes each endpoint by at most 2/J.

Both failure exponents in the fixed-margin proof are at most −c₀wd in base n for an absolute c₀>0. For grade two use the full l nonzero coordinates. For higher grades use the fixed extra margin above. For assignment mixing, the main term divided by d is −(3−2A−c)/2, with error at most (2−A)γ+10γ+O(1/d+1/J). These uniform estimates follow before taking limits from Q_block=O(d²), k≤d, and the displayed bound on log_n d. The union over 2^s assignments and the polynomial number of tags preserve failure probability n^(−Ω(wd)).

The score and precision formulas use the actual d,a,h, all polynomial in n, and the scalar graph construction uses a constant number of shears. The fractional tag guard n>32(Q_block+l ceil(log₂ p)) still holds. Algebra and final padding to degree equal to the modulus cost polynomial time in n with absolute exponents. This proves the quasipolynomial composition. A uniform supply of these primes remains unproved.

Equivalently, suppose an unrestricted bounded-error quantum quasipolynomial solver exists and NP lies outside that time class. Then for **every** fixed B there are infinitely many source sizes s for which the whole displayed degree window contains no prime satisfying the displayed size and congruence conditions. This implication uses no independent prime-distribution assumption. It follows by negating the every-size hypothesis, and it does not decide which of its premises holds.

## The exact condition on successive prime records

For \(j\ge1\), let \(P_j\) be the least prime in the union of the two classes \(1,-1\bmod 2^{j+1}\). Define
\[
 b_j=\sqrt2\,j-\log_2 P_j,\qquad R(J)=\max_{1\le j\le J}b_j .
\]
The prime hypothesis above is equivalent to the existence of a fixed \(\delta>0\) such that \(R(J)\ge J^\delta\) for every sufficiently large integer \(J\).

Indeed, put \(x_s=\log_2(s+2)\) and \(C=100000\). At source size \(s\) the hypothesis asks for some \(j\le x_s^B\) satisfying \(b_j\ge Cx_s\). Given large \(J\), take \(s=\lfloor 2^{J^{1/B}}\rfloor-2\). Then \(x_s\le J^{1/B}\) and \(x_s\ge J^{1/B}-1\), yielding the claimed bound, for example with \(\delta=1/(2B)\). Conversely, if the record bound holds, choose any fixed \(B>1/\delta\) and set \(J=\lfloor x_s^B\rfloor\). Then \(R(J)\ge Cx_s\) eventually, giving the required witness.

Equivalently, the strict record heights must be unbounded and, writing \(j_i\) for their indices and \(r_i=b_{j_i}\), one needs \(j_{i+1}\le r_i^{O(1)}\) eventually. On \(j_i\le J<j_{i+1}\) the record is exactly \(r_i\), so the condition in the preceding paragraph can be tested at \(J=j_{i+1}-1\). Infinitely many favorable degrees with no control of either the margin or its waiting time leave this coverage question open.

## Averaged progression errors after deleting every witness

Let \(\alpha=1/\sqrt2\) and delete the prime weights at all odd primes \(p\) satisfying
\[
 \max\{v_2(p-1),v_2(p+1)\}\ge\alpha\log_2 p .
\]
More precisely, define \(D(p)=\log p\) at these primes and \(D(m)=0\) at every other positive integer, including all prime powers of exponent at least two. The modified arithmetic function is \(\widetilde\Lambda=\Lambda-D\), with \(\Lambda\) the von Mangoldt function. Every prime satisfying the reduction's congruence at degree \(2^j\) and \(p\le 2^{\sqrt2 j}\) belongs to the deletion set. Thus the prime support of \(\widetilde\Lambda\) supplies no such witness, even before imposing the source-size margin.

For an interval \(I\subseteq[1,X]\), a reduced residue \(a\bmod q\), and weights \(f\), write
\[
 \Delta_I(f;a,q)=
 \sum_{\substack{m\in I\\m\equiv a\bmod q}}f(m)
 -\frac1{\varphi(q)}\sum_{\substack{m\in I\\(m,q)=1}}f(m).
\]
For \(1\le Q\le X\), the following bound holds uniformly over partial intervals, including all prefixes:
\[
 \sum_{q\le Q}\max_{(a,q)=1}\sup_{I\subseteq[1,X]\ {\rm interval}}
       |\Delta_I(D;a,q)|
 \ \ll\ (Q+X^{1-\alpha})\log^3(2X).
 \tag{1}
\]
To see this, split \([1,X]\) into dyadic bands \([Y,2Y)\), truncating the last band. All deleted primes in one band are \(1\) or \(-1\bmod d_Y\), where \(d_Y=2^{\lceil\alpha\log_2Y\rceil}\). The intersection of each of these two classes with \(a\bmod q\) is empty or is a progression modulo \(\operatorname{lcm}(q,d_Y)\). Its intersection with any partial band contains at most
\[
 1+\frac{Y\gcd(q,d_Y)}{q\,d_Y}
\]
integers. Each contributes at most \(\log(2Y)\). The coprime mean in the discrepancy is an average of the reduced-class masses, so the same pointwise bound controls it. Finally,
\[
 \sum_{q\le Q}\frac{\gcd(q,d_Y)}q
 =\sum_{\substack{h\mid d_Y\\h\le Q}}
   \frac{\varphi(h)}h\sum_{u\le Q/h}\frac1u
 \le \tau(d_Y)(1+\log Q).
\]
Here \(\tau(d_Y)=O(\log(2Y))\) and \(Y/d_Y\le Y^{1-\alpha}\). Summing over the bands gives (1). Taking just the two unrestricted residue classes in each band also gives total deleted mass \(O(X^{1-\alpha}\log(2X))=o(\sqrt X)\).

For every fixed \(\theta<1\) and \(A>0\), (1) is \(o(X/\log^A X)\) for \(Q\le X^\theta\). By linearity of discrepancy, replacing \(\Lambda\) by \(\widetilde\Lambda\) preserves any Elliott–Halberstam bound at these levels that holds for \(\Lambda\), including the unconditional Bombieri–Vinogradov range. The estimate is uniform even if the maximizing interval is chosen separately for each modulus. Thus estimates of these average discrepancies alone cannot distinguish prime support supplying witnesses from a modified support containing none. This comparison between arithmetic functions leaves open arguments using further identities specific to the primes. [D. H. J. Polymath, Definition 2.1, Claim 2.2 and Theorem 2.3](https://arxiv.org/pdf/1407.4897#page=5)

For actual primes in powers of a fixed prime modulus, Li's Theorem 11 gives the exponent \(1/0.4752\), about \(2.10438\). The prime-power averaging result of Baier and Pujahari assumes pairwise coprime moduli, so at most one modulus from the chain \(2^{j+1}\) can belong to such a family. Infinitely many witnesses with the plus sign alone would give infinitely many Proth primes, because \(2^{v_2(p-1)}\ge2^{j+1}>\sqrt p\); allowing either sign also permits all sufficiently large witnesses to occur in the minus progression. [Li, Theorem 11](https://runbolicarey.com/assets/downloads/The_number_of_primes_in_short_intervals_and_numerical_calculations_for_Harman_s_sieve.pdf#page=36) · [Baier and Pujahari](https://arxiv.org/abs/2107.04348) · [Borsos, Kovács and Tihanyi](https://doi.org/10.1007/s11139-021-00536-2)
