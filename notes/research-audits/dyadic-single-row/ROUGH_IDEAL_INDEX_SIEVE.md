# A rough principal subideal in a translated coordinate box

Alexander Kolpakov

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), and \(I\) an invertible fractional \(R\)-ideal. Write \(I\) in any integral basis of its underlying abelian group. The matrix \(J\) of multiplication by \(\zeta_{2n}\) suffices for the algorithm. Unsubscripted logarithms are natural.

**Theorem.** Given an integer \(Y\ge2\), one can find a nonzero \(b\in I\) for which every rational prime divisor of \(D=[I:Rb]\) exceeds \(Y\), in expected quantum time polynomial in the written input length, \(n\), and \(\log Y\). Sample ordinary coordinates independently from intervals of the same length with arbitrary prescribed integer origins. A sufficient interval length has logarithm
\[
 O\bigl(\log(n+1)+(1+\log Y)(1+\log\log(3+Y))\bigr).
\]
The success probability per draw is at least \(c(1+\log^+(Y/(2n)))^{-2}\), where \(c>0\) is absolute and \(\log^+u=\max(0,\log u)\). Every accepted output satisfies
\[
 Rb+Rx=I\qquad\text{for every }0\ne x\in I\text{ with }[I:Rx]\le Y.
\]

## Local densities

For a uniform element of \(I/pI\), let \(\alpha_p\) be the probability of failing to generate that module over \(R/pR\). The module is free of rank one over this finite product of local rings by invertibility. Failure is equivalent to \(p\mid[I:Rb]\) for nonzero \(b\). At \(p=2\) there is a unique maximal ideal with residue field of order two, so \(\alpha_2=1/2\). At odd \(p\) put \(f=\operatorname{ord}_{2n}(p)\). The \(n/f\) factors are fields of order \(p^f\). Consequently
\[
 1-\alpha_p=(1-p^{-f})^{n/f},\qquad
 \alpha_p\le \frac{n}{f p^f}<\tfrac12 .
\]
Here \(p^f\ge2n+1\). The joint local law for a finite set of primes is the product law under uniform sampling modulo their product.

The sum of the nonsplit defects is uniformly bounded. For even \(f\), the identity \(v_2(p^f-1)=v_2(f)+\max(v_2(p-1),v_2(p+1))\) gives \(p\ge 2n/f-1\). For \(n\ge4\) the exponent of \((\mathbb Z/2n)^\times\) gives \(f\le n/2\). With \(x=n/f\ge2\), comparison with the integral of \(t^{-f}\) gives
\[
 \sum_{p:\,\operatorname{ord}_{2n}p=f}\frac{n}{f p^f}
 \le x^{1-f}+\frac{x^{2-f}}{f-1}.
\]
Summing even over all integer \(f\ge2\) gives a bound of 3. For \(n=2\) the only nonsplit order is 2 and the sum is at most \(\sum_{m\ge2}m^{-2}<1\).

For \(q=2n\), the split primes satisfy \(p\equiv1\bmod q\). Up to \(2q\) only \(q+1\) can contribute. For \(x\ge2q\), Brun–Titchmarsh gives \(\pi(x;q,1)\le 2x/(n\log(x/q))\). Partial summation from \(2q\) to \(Y\) bounds the endpoint term by \(2/\log 2\) and the integral by \(2\log(\log(Y/q)/\log 2)\) if \(Y>2q\). Thus
\[
 n\sum_{\substack{p\le Y\\p\equiv1\bmod q}}\frac1p
 \le 6+2\log(1+\log^+(Y/q)).
\]
Also \(n\sum_{p\equiv1\bmod q}p^{-2}\le n q^{-2}\sum_{j\ge1}j^{-2}<1\).
Using \(-\log(1-z)\le z+2z^2\) for \(z\le1/2\) on the split factors and \(-\log(1-\alpha_p)\le2\alpha_p\) elsewhere yields
\[
 P_Y=\prod_{p\le Y}(1-\alpha_p)\ \ge\
 \frac{c_0}{(1+\log^+(Y/q))^2}
\]
for an effective absolute \(c_0>0\). This uses the uniform inequality for an individual progression. [Montgomery and Vaughan, *The large sieve*, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3). [Lenstra and Pomerance, Lemma 10.1, statement of the inequality](https://math.dartmouth.edu/~carlp/aks0328.pdf#page=30).

## A box with polynomial written length

Here are integer parameters that avoid generating the primes up to \(Y\). Take \(L=\lceil\log_2(Y+1)\rceil\), \(S_0=20+2\lceil\log_2(2+L)\rceil\), \(r=20(S_0+1)+1\) and
\[
 W=(n+1)(r+1)(Y+2)^{3r+4}.
\]
The preceding estimates give \(S=\sum_{p\le Y}\alpha_p\le S_0\). In particular \(P_Y\ge e^{-2S_0}\). Choose every coordinate from an interval of \(W\) consecutive integers, allowing independent origins.

In the product law the odd Bonferroni sum through degree \(r\) is at most \(P_Y\) and differs from it by at most the elementary symmetric sum of degree \(r+1\), bounded by
\[
 \frac{S^{r+1}}{(r+1)!}\le
 \left(\frac{eS_0}{r+1}\right)^{r+1}\le\tfrac14 e^{-2S_0}.
\]
For any set of at most \(r\) of the primes, their product \(m\) is at most \(Y^r\). The variation distance of the actual coordinate residues modulo \(m\) from uniform is at most \(nm/W\). Indeed the one-coordinate counts differ from \(W/m\) by less than one, and the variation distance of independent products is at most the sum of the marginal distances. There are at most \((r+1)Y^r\) terms in the truncated sum. Its accumulated change from uniform is at most
\[
 (r+1)nY^{2r}/W\le\tfrac14 e^{-2S_0}.
\]
Bonferroni in the actual box gives success at least \(P_Y-\tfrac12e^{-2S_0}\ge P_Y/2\). The vector zero fails the local test at 2. The truncation is used only to prove the probability. Sampling requires no enumeration of its terms.

## Arithmetic and use of the anchor

Compute \(D=|\det[b,Jb,\ldots,J^{n-1}b]|\) in the written ordinary basis. Reject \(D=0\) and accept \(D=1\). For \(D>1\), use quantum integer factoring, verify primality of every listed prime and verify that the prime powers multiply to \(D\). Retry a failed factorization. Accept a verified factorization exactly when all its primes exceed \(Y\). These checks give a zero-error accepted output. The bit length of \(D\) is polynomial by Hadamard's inequality, including the bit lengths of the interval origins and of \(J\). Standard random-bit sampling by rejection is uniform on each interval and has bounded expected overhead. Verified factorization and the inverse success probability above give the stated expected complexity. If \(Y\) is polynomial in the input length, classical trial division up to \(Y\) also suffices. [Shor, *Polynomial-time algorithms for prime factorization and discrete logarithms on a quantum computer*](https://arxiv.org/abs/quant-ph/9508027).

For an accepted \(b\), the ideals \(\mathfrak b=(b)I^{-1}\) and \((x)I^{-1}\) have coprime norms whenever \([I:Rx]\le Y\). Their sum is \(R\), which proves the simultaneous assertion. An ordinary primitive anchor, if wanted, is obtained by dividing \(b\) by the gcd of its written coordinates. Its index divides \(D\).

For a metric application let the input independently supply a cap implying \([I:Rx]\le Y\) for the sought words. The theorem then supplies one anchor making every such word a generator in \(I/Rb\). The precise fraction of all labels in that quotient that generate is
\[
 \prod_{\mathfrak p\mid\mathfrak b}(1-(N\mathfrak p)^{-1})
 \ \ge\ 1-\frac{\log D}{Y\log Y}.
\]
Indeed \(I/Rb\) is invertible, hence free of rank one over the finite semilocal ring \(R/\mathfrak b\), and \(\mathfrak b\) has at most \(\log D/\log Y\) distinct prime divisors. The index \(D\) can be numerically large even when its binary length is polynomial. To recover a shortest word one still needs to find a winning generator label or otherwise search across those labels. A complementary deterministic construction makes each pair of columns of an ordinary basis generate the ideal. [Pairwise ideal basis](PAIRWISE_IDEAL_BASIS.md).
