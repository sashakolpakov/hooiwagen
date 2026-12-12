# The split-prime requirement in the odd-block Lee construction

Let \(n=dm\) be a power of two, with even \(d\). In \(R=\mathbb Z[X]/(X^n+1)\), the map to \(\mathbb F_2[X]/(X^d-1)\) records the coefficient sum modulo two in each residue class of exponents modulo \(d\). Its all-ones coset has squared coefficient minimum \(d\). Its closest words consist of one signed monomial in each of the \(d\) blocks, giving \(S=(2m)^d\) choices.

For a prime \(p\equiv1\bmod 2n\) and \(\omega\in\mathbb F_p\) of order \(2n\), add the \(k=d/2\) evaluations at \(\omega,\omega^3,\ldots,\omega^{2k-1}\). Every nonzero word of the joint homogeneous kernel has squared norm at least \(2k+2=d+2\). Indeed a nonzero coefficient word of Lee weight at most \(2k\) gives a multiset of that many signed roots with no antipodal pair. If the specified odd moments vanish, \(D(T)=\prod_a(1-aT)\) satisfies \(D(-T)/D(T)=1\bmod T^{2k+1}\) by logarithmic expansion. Here \(p>2k\). Since \(\deg D\le2k\), \(D\) is even, which contradicts the absence of antipodal pairs. Homogeneous block parities then make the Lee weight even. Squared coefficient length dominates Lee weight.

At most \(p^k\) odd-prime syndromes occur on the \(S\) closest words. A uniform signed closest word samples a fiber of size at least \(S/(2p^k)\) with probability at least one half. The sample itself certifies the affine minimum \(d\). The remaining uncertified quantity for this probability statement is the size of the particular sampled fiber. A primitive root of the required order is obtainable by raising a random unit to \((p-1)/(2n)\) and checking its \(n\)-th power is \(-1\), with success probability one half.

## How small the prime must be

The natural logarithm of the lower bound before the factor of two is
\[
               d\log\frac{2n}{d\sqrt p}.
\]
Its maximum over positive real \(d\) is \(2n/(e\sqrt p)\). When \(n/\sqrt p\) grows, a dyadic \(d\) in \([n/(2\sqrt p),n/\sqrt p]\) attains a constant fraction of that maximum. Thus this count exceeds \(\exp(C\log^2 n)\) for arbitrarily large \(C\) along a family only if \(n/\sqrt p\) dominates \(\log^2 n\) along a subsequence. In particular, one needs \(p=o(n^2/\log^4 n)\) along that subsequence. To exceed every \(\exp((\log n)^C)\) requires \(n/\sqrt p=(\log n)^{\omega(1)}\).

Even a lower bound greater than one requires \(p<(2n/d)^2\). Write \(p-1=2^a u\) with \(u\) odd. Then \(2^a\ge2n>\sqrt p\), whence \(u<2^a\). Consequently an infinite supply by this argument, even allowing the dyadic dimension to be chosen *after* the prime, implies infinitely many Proth primes. Their infinitude is open. Linnik's theorem or the usual GRH bound of order \((2n)^2\log^2(2n)\) does not prove the supply needed here. A specially structured rich fiber could exceed the counting lower bound. [Borsos, Kovács and Tihanyi, §1](https://link.springer.com/article/10.1007/s11139-021-00536-2)

A larger residue field in the same scalar-moment construction also faces this restriction. If \(Q=\ell^f<(2n/d)^2\), \(d\ge4\), and \(2n\mid Q-1\), then \(f=1\) for all sufficiently large \(n\). For odd \(f>1\), \(v_2(\ell^f-1)=v_2(\ell-1)\) and \(\ell\ge2n+1\). For even \(f\), the lifting-the-exponent identity gives \(2n\le 2^{v_2(f)}(\ell+1)\le f(\ell+1)\). Since \(Q<4n^2\) entails \(f=O(\log n)\), every \(f\ge4\) gives \(Q\ge(2n/f-1)^4>4n^2\) eventually. For \(f=2\), \(Q\ge(n-1)^2>(2n/d)^2\). In an odd composite integer modulus, an element of exact order \(2n\) also requires a prime factor \(p\equiv1\bmod 2n\), by reduction to a prime-power factor and the odd order of the reduction kernel. These observations concern the scalar-moment count with debit \(Q^k\). Extra Frobenius relations would require their own distance and counting proofs.

## Certified finite choices and precedents

PARI proved primality of the following \(p\). The last column is the floor of \(\log_2(S/p^k)\), verified by integer comparisons. It is an existence lower bound for the richest exact coset. Sampling as above costs at most one bit in this guarantee.

| \(n\) | \(p\) | \(d\) | \(k\) | Bits |
|---:|---:|---:|---:|---:|
| \(65\,536\) | \(786\,433\) | 64 | 32 | 77 |
| \(16\,777\,216\) | \(167\,772\,161\) | 1,024 | 512 | 1,371 |
| \(4\,294\,967\,296\) | \(77\,309\,411\,329\) | 8,192 | 4,096 | 15,687 |

Bennett and Peikert explicitly attribute the omitted even Lee checks to Berlekamp and construct locally dense ordinary lattices from Reed–Solomon codes. Liu, Feng and Pan obtain deterministic hardness for rank-two modules at **odd prime conductors**. Earlier dyadic work here treats reciprocal odd moments, ordinary small-radius coset populations, and a degree-128 parity-repaired example with a certified exact affine floor. The \(d\) simultaneous odd block conditions certify an exact floor for every syndrome actually sampled in the present construction. This does not supply an asymptotic prime sequence, an invariant checker for arbitrary source constraints, or a reduction to homogeneous dyadic SVP. [Bennett–Peikert, §3](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.APPROX/RANDOM.2023.37) · [Liu–Feng–Pan](https://arxiv.org/abs/2609.01469) · [Dyadic reciprocal Lee theorem](../../../manuscripts/dyadic-decoding/reciprocal-lee.tex) · [Earlier exact affine floor](EXACT_AFFINE_FLOOR_LIMITS.md)
