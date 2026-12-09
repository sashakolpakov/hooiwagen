# Minimization with a primitive first physical label

Alexander Kolpakov

An exact optimizer restricted to primitive roots in the multiplicative group of an odd prime-power modulus suffices for unrestricted fixed-rank marked SVP. The reduction uses the canonical coefficient metric, unit taps, and a first tap equal to one. An old prime endpoint with \(r\) tracks gives \(2r+1\) tracks at the same dyadic degree. Two tracks suffice when the old endpoint has one. The reduction prices the transformation and the number of restricted searches. The cost of the restricted optimizer is still open. [Unrestricted source-to-prime compiler](PRIME_CANONICAL_FIRST_MINIMUM.md)

Let \(p\) be prime, \(\xi\) have order \(2n\) modulo \(p\), and \(c_j\) be nonzero modulo \(p\). Put
\[
 F(t)=\sum_{j=1}^{r}\sum_{i=0}^{n-1}[c_jt\xi^i]_p^2,\qquad
 \mu=\min_{t\ne0}F(t).
\]
Brackets denote centered integer representatives. Require \(p>4n\sqrt{2r+1}\) and \(\mu<p^2/32\). Both hold at a sufficiently large public compiler scale. Indeed the numerator lattice has dimension \(D=rn\), covolume \(p^{D-1}\), and by the Minkowski cube bound has a nonzero word of squared norm at most \(D p^{2-2/D}\). When this is below \(p^2/32\), its label is nonzero. The compiler permits increasing \(p\) at polynomial bit cost.

## Changing the additive generator

Multiplying all taps by a public \(\lambda\in\mathbb F_p^\times\) leaves the numerator lattice unchanged. An old label \(t\) becomes \(t/\lambda\). For uniform \(\lambda\), this is a multiplicative primitive root with probability \(\varphi(p-1)/(p-1)\). If \(p-1\) has \(h\) distinct prime divisors, its \(j\)-th smallest divisor in that list is at least \(j+1\), so the probability is at least \(1/(h+1)\). Thus \(\lceil(1+\log_2 p)\log(1/\delta)\rceil\) independent twists cover a fixed unknown winner with probability at least \(1-\delta\), without factoring \(p-1\). Take the least verified old grade among the returned words.

Given a primitive root \(g\), there is also a covering bank of consecutive twists \(g^j\) of polynomial size in \(\log p\). If \(t=g^u\), the renamed exponent is \(u-j\). Iwaniec's bound for the Jacobsthal function gives a coprime exponent in every interval of \(O((h\log(2h))^2)\) consecutive integers. The bank uses only powering once \(g\) is supplied. With a factorization of \(p-1\), testing candidates for \(g\) and certifying their order costs polynomially many modular operations per trial. [Iwaniec, *On the problem of Jacobsthal*](https://doi.org/10.1515/dema-1978-0121)

Merely changing a multiplicative generator to \(g^d\) multiplies exponents by a unit modulo \(p-1\), preserving their gcd with \(p-1\). Changing the dyadic generator to \(\xi^u\) for odd \(u\) permutes the same signed orbit on each track and preserves \(F(t)\) pointwise. The common twist works when the additive generator can be named. With a fixed physical first tap it would be undone by renormalization. For example \(n=2,p=17,\xi=4,c_1=1\) has first grade 17 only at labels \(\pm1,\pm4\). The integer basis \((1,4),(4,-1)\) is orthogonal of squared length 17 and determinant \(-17\), so this lists the whole shell. None of those labels has order 16.

One restricted call suffices with success probability at least \(0.99\) when the source compiler chooses its prime. Sample \(p\in[X,2X]\) with \(p=1+2n\bmod4n\) and \(p=2\bmod l\) for all odd primes \(l\le1000\). Let \(J=(p-1)/(2n)\). Reject \(p\) unless the sum of \(1/l\) over prime divisors \(l\le(\log_2 p)^2\) of \(J\), plus \(1/\lfloor\log_2 p\rfloor\), is at most \(0.01\). Trial division has polynomial bit cost and the added term bounds the contribution from all larger prime divisors. Thus \(\varphi(J)/J\ge0.99\) at every accepted prime. To price the rejection, apply Siegel–Walfisz also to each extra congruence \(p=1\bmod l\) with \(1000<l\le(\log_2(2X))^2\). The initial modulus is \(O(n)\) with an absolute constant, and the joint moduli are polynomial in \(\log X\). Conditional on primality in the initial progression, the expected divisor sum is at most \(\sum_{l>1000}1/[l(l-1)]+o(1)\le0.001+o(1)\); the sum can be enlarged to all integers for the displayed upper bound. Markov's inequality gives constant acceptance probability at large scales. Increasing the starting scale as in the prime compiler prices the finite initial range. For \(H=\langle\xi\rangle\), a coset \(g^uH\) contains a full primitive root exactly when \(\gcd(u,J)=1\), since units modulo \(p-1\) surject onto units modulo \(J\). All labels in a winning coset have the same physical grade. After one uniform twist this condition holds for a fixed winning coset with probability \(\varphi(J)/J\). The fixed factor 2 used in the two-track version below preserves uniformity of the twist. Neither the acceptance test nor the transformation requires a factorization. [Prime sampling and its uniform range](PRIME_CANONICAL_FIRST_MINIMUM.md)

## A normalized prime-power endpoint

Take \(a=2n+2,\ q=p^a,\ L=q/p\), and Hensel-lift \(\xi\) to \(\xi'\) with \((\xi')^n=-1\bmod q\). Its order remains \(2n\). For a twist \(\lambda\) use the taps
\[
                 1,\qquad L\lambda c_j+1,\quad L\lambda c_j-1
                 \quad(1\le j\le r)
\]
with common ratio \(\xi'\). They are units since \(p\mid L\). Denote the first physical track by \(d_i=[k(\xi')^i]_q\) and the two tracks of pair \(j\) by \(v_{ji}^{+},v_{ji}^{-}\). The restricted labels \(k\) have order \(\varphi(q)\) in \((\mathbb Z/q)^\times\).

For **every** output of total energy \(E<q^2/8\), each \(v_{ji}^{+}-d_i\) and \(v_{ji}^{-}+d_i\) has absolute value \(<q/2\), by Cauchy–Schwarz. Their common residue is \(L\lambda c_jk(\xi')^i\); the centered value is \(L[\lambda c_j(k\bmod p)\xi^i]_p\). Squaring the pair gives the exact identity
\[
                  E=2L^2 F(\lambda(k\bmod p))+(2r+1)\|d\|^2.       \tag{1}
\]
For a restricted output its decoded old label is nonzero.

To attain a winning old label \(t\), take a twist with \(t/\lambda\) primitive modulo \(p\). Prescribe a lift \(k_2\bmod p^2\) of this value that is primitive modulo \(p^2\). Exactly one of its \(p\) lifts fails: the derivative of \(x^{p-1}-1\) is nonzero at the given residue. Every further lift is primitive modulo \(p^a\), by the binomial valuation \(v_p(k^{(p-1)p^j}-1)=j+1\).

The possible integral first tracks for \(k\equiv k_2\bmod p^2\), before centering, form one coset of \(p^2N_{p^{a-2}}\), where \(N_b=b\mathbb Z^n+\mathbb Z(1,\xi',\dots,(\xi')^{n-1})\). Its unscaled covolume is \(b^{n-1}\). Minkowski gives a nonzero word in \(N_b\) of length at most \(\sqrt n\,b^{1-1/n}\). Its \(n\) signed rotations are independent by irreducibility of \(X^n+1\). Nearest-plane rounding in this rotation basis has squared error at most a quarter of the sum of squared Gram–Schmidt lengths, yielding the coset bound
\[
           \|d\|\ \le\ \frac n2 p^{\,a-(a-2)/n}
                       =\frac{n}{2p}L.                              \tag{2}
\]
In particular all these coordinates are centered. For the chosen \(k\), the integral candidates \(L[t c_j\xi^i]_p\pm d_i\) and the first track have total energy \(2L^2\mu+(2r+1)\|d\|^2<2L^2\mu+L^2<q^2/8\); thus the candidates are centered as well. Equation (1) applies to every minimizing restricted output of that twist and forces its decoded grade to equal \(\mu\). Taking \(\lfloor E/(2L^2)\rfloor\) also gives \(\mu\) in a successful twist. On every other twist, always compare verified old words. The reduction need not find the covering witness in (2). Powers, taps and Hensel lifts have polynomial bit cost because \(\log q=(2n+2)\log p\).

## Two tracks for a unary prime input

Use only \(L\lambda c_1+1,L\lambda c_1-1\). Divide both taps modulo \(q\) by the first to normalize it. The new first physical label is the old parameter \(k\) times \(L\lambda c_1+1\), equal to \(k\bmod p^2\), so both have the same primitivity status. Below \(q^2/8\) the sum and difference of the centered output coordinates are centered representatives of their common modular formulas. Therefore
\[
    2E=L^2 F(2\lambda(k\bmod p))+\|d'\|^2,
                 \qquad d'_i=[2k(\xi')^i]_q .                        \tag{3}
\]
For an attaining witness put \(o_i=[t c_1\xi^i]_p\). Choose a twist with \(t/(2\lambda)\) primitive modulo \(p\) and prescribe a primitive lift \(k_2\bmod p^2\). In the dummy coset belonging to \(2k_2\bmod p^2\), also prescribe \(d'_i=o_i\bmod2\) at every site. All parities are available because the difference lattice contains \(q\mathbb Z^n\) and \(q\) is odd. Its parity-zero sublattice is exactly twice the difference lattice, whose index in \(\mathbb Z^n\) is odd. Hence the radius in (2) at most doubles, and \(\|d'\|<L\). Both integral vectors \((L o\pm d')/2\) have the required residues and are centered since their total energy is less than \(q^2/8\). Formula (3) now gives the old minimum from any winning restricted output on a successful twist. The lift uses a prime power; this construction does not produce a normalized prime-to-prime transfer.

## Removing the restriction on these same outputs

In the paired-track construction, the unrestricted homogeneous minimum at this new modulus comes from labels \(k=ph\) and equals \((2r+1)p^2\mu(N_{p^{a-1}})\), independently of the old taps and twist. Indeed all its tracks then equal the first track up to sign, so the grade on this sector has the given form. Minkowski gives an attaining upper bound divided by \(L^2\) of \((2r+1)n p^{2-2(a-1)/n}<1\) under the stated scale. This is attained at a nonzero label, since the centered zero-label axes cost \(q^2\). Any remaining label below \(q^2/8\) has old input nonzero and grade at least \(2L^2\) by (1). In the two-track construction the value is likewise \(2p^2\mu(N_{p^{a-1}})\). The same upper bound with factor two is less than \(L^2/2\), whereas every nonzero old input costs at least \(L^2/2\) by (3). Thus removing the primitive restriction on these very instances changes the decoded minimum. The reduction above uses the restricted optimization call.
