# Canonical shorter arms in the correct binary class

Alexander Kolpakov

There is an explicit degree-256 ideal with the ordinary coefficient metric whose first shell is one signed rotation orbit at grade three. Every arm that decodes to a shortest word has grade at least 256, attained by one phase. Its correct binary class also contains an arm of grade 80. In degree \(N=256e\), for every dyadic \(e\), the extended ideal has \(512^e/(2N)\) distinct normalized arms of grade \(80e\) in the correct class, while the cheapest useful arm costs \(256e\). This gives an exponential bound on the success probability of conditional Gaussian sampling in that very class, at every positive inverse temperature. [One-arm decoder](ONE_ARM_DIFFERENCES_AT_A_SHORT_BINARY_ADDRESS.md) · [Rotation normalization](ONE_AFFINE_REPRESENTATIVE_PER_ROOT_ORBIT.md)

## A canonical ideal and its entire first shell

Put \(b=256\), \(R=\mathbb Z[\eta]\), with \(\eta\) a primitive \(2b\)-th root, and take
\[
 p=67073,\quad a=36301,\quad P=(p,\eta-a),\quad I=P/\bar P.
\]
The residue \(a\) has order 512 modulo the prime \(p\). The squared grade \(q_0\) is the sum of the squares of the power-basis coefficients, equivalently the normalized Hermitian trace. Since \(R\) is self-dual for this form and \(I\bar I=R\), the physical lattice \(I\) is integral unimodular. Also \(p^{12}<2^b\).

Here \(I\cap R=P\). For nonintegral \(y\in I\subseteq\bar P^{-1}\), the numerator \(z=py\in R\) vanishes modulo \(p\) at every evaluation site except possibly \(a^{-1}\). Hence, for some nonzero \(k\bmod p\), its coefficients satisfy \(z_i\equiv k a^i\bmod p\). Indeed the vector \((a^i)_{i<b}\) vanishes at every other site by the geometric series, and spans the one-dimensional space with this support. The unconstrained least squared numerator for a fixed \(k\) is the sum of the squares of the centered remainders. Multiplying \(k\) by \(a\) signed-rotates these remainders. The exact minimum over the 131 orbits is \(76\,383\,537\,276>16p^2\). This is a lower bound for all nonintegral grades after division by \(p^2\).

There are no integral words of grades one or two in \(P\), by the order of \(a\). A word of grade three has three signed monomials. Absorb each sign into its exponent modulo 512 and rotate one term to 1. The full list of unordered remaining exponent pairs satisfying the evaluation at \(a\) is
\[
 (71,175),\qquad(104,441),\qquad(337,408).
\]
These differ only by the choice of the term rotated to 1. Thus \(w=1+\eta^{71}+\eta^{175}\) and its 511 other rotations constitute the first shell.

For odd \(j\bmod 512\) let \(S_j=2/(1-\eta^j)=\sum_{i<b}\eta^{ij}\). A useful arm has the form \(S_j x\) with \(x\) in the first shell. Every such arm is integral with all coefficients odd, since modulo two \(S_j\) is the all-ones vector and the sum of the coefficients of \(x\) is odd. Its grade is at least \(b\). At \(j=197\) every coefficient of \(S_jw\) is \(1\) or \(-1\), so the bound is exact.

## A shorter fractional arm

For each \(0\le i<b\) start with the unique odd integer \(z_i\in(-p,p)\) congruent to \(16a^i\bmod p\). Add \(2p\) to \(z_{86}\) and subtract \(2p\) from \(z_{133}\). Set \(y=z/p\). Its squared numerator is \(359\,902\,986\,320=80p^2\).

To verify ideal membership, the same Fourier calculation gives \(z\in pR/\bar P\), where the quotient denotes the fractional ideal product. In addition \(z(\alpha)\equiv0\bmod p^2\) for \(\alpha=1155234580\equiv a\bmod p\), with \(\alpha^{256}\equiv-1\bmod p^2\). Evaluation at this simple lifted root has kernel \(P^2\). These two conditions give \(z/p\in P/\bar P\). At two the ideal \(I\) is locally the coefficient ring. The coefficients of \(z\) are all odd and \(p\) is odd, so \(y\equiv S_jw\bmod 2I\). At every odd prime this congruence follows from the two words already belonging to \(I\). Thus \(y\) is in the nonzero decoder address and its grade 80 is strictly below the first useful grade.

## Extension to arbitrarily high degree

Let \(\xi\) have order \(2N\) with \(N=eb\), \(\xi^e=\eta\), and put \(I_e=I\mathbb Z[\xi]\). The relative integral power basis gives \(e\) orthogonal packets \(\xi^i I\) in the coefficient metric. This uses extension of the already specified ideal and requires no choice or splitting of primes above \(P\) in the upper field. Every first of \(I_e\) is a singleton packet containing a lower first. They form one orbit of \(2N\) words at grade three. An upper useful arm again has \(N\) odd integral coefficients and costs at least \(N\). The upper phase \(j=197\) attains equality because its geometric series factors as \(S_{197}\sum_{i<e}\xi^{197i}\), with one copy of the lower arm in each packet, up to rotation.

In each packet choose any of the 512 lower rotations of \(y\) independently. The \(512^e\) resulting words are distinct with identical grade \(80e\). Every power-basis coefficient is odd at two. Thus their common binary class is the same all-ones class as the useful arms, fixed by the upper mark. It has exact relative dyadic valuation \(N-1\), since its binary polynomial is \((1+X)^{N-1}\). The constructed set is invariant under upper rotations, including the packet wrap by \(\eta\). Root normalization therefore leaves exactly \(512^e/(2N)\) members of this set in the prescribed slice and binary class.

For each odd \(j\bmod 2N\), useful arms from all original shortest words form one rotation orbit, and \(S_{-j}=-\xi^j S_j\). Hence there are at most \(N/2\) normalized useful arms. Under weights \(\exp(-tq_0)\) in the correct normalized binary class, their total probability is at most
\[
        \frac{N^2}{512^e}\exp(-176et).
\]
This holds for \(t>0\) on the full class, and for \(t\ge0\) with a finite grade cap at least \(N\), including the guaranteed cap \(N\mu=3N\). Choosing \(k\) packets equal to \(S_{197}w\) and the other \(e-k\) equal to \(y\) gives \(e\) distinct grades \(80e+176k\), \(0\le k<e\), all strictly below the first useful grade in the same normalized address. This example bounds individual sampling and listing. The canonical grades are integers, so there are at most \(3N+1\) distinct grades through that cap. On any canonical unitary ideal of degree \(N\), Minkowski's cube bound gives \(\mu\le N\) and thus at most \(N^2+1\) distinct grades through \(N\mu\). Testing for a useful representative at a named grade remains a separate problem.

## Exact replay

The following standard-library Python verifies all finite arithmetic used above, including the fractional lower bound and both local membership tests.

```python
from itertools import combinations
from math import isqrt

b, p, a, alpha = 256, 67073, 36301, 1155234580
assert all(p % d for d in range(2, isqrt(p) + 1))
assert pow(a, b, p) == p - 1 and p**12 < 2**b
assert alpha % p == a and pow(alpha, b, p*p) == p*p - 1
roots = [pow(a, i, p) for i in range(2*b)]

seen = set()
bounds = []
for k in range(1, p):
    if k in seen:
        continue
    seen.update(k*r % p for r in roots)
    digits = [k*r % p for r in roots[:b]]
    bounds.append((sum(min(t, p-t)**2 for t in digits), k))
assert len(seen) == p-1 and len(bounds) == 131
assert min(bounds) == (76383537276, 20) and min(bounds)[0] > 16*p*p

triples = [(i, j) for i, j in combinations(range(1, 2*b), 2)
           if i % b and j % b and (i-j) % b
           and (1 + roots[i] + roots[j]) % p == 0]
assert triples == [(71, 175), (104, 441), (337, 408)]
arm = [0]*b
for i in range(b):
    for l in (0, 71, 175):
        h = (197*i+l) % (2*b)
        arm[h % b] += 1 if h < b else -1
assert set(arm) == {-1, 1}

digits = [16*r % p for r in roots[:b]]
z = [t if t % 2 else t-p for t in digits]
z[86] += 2*p
z[133] -= 2*p
assert all(t % 2 and t % p == digits[i] for i, t in enumerate(z))
assert sum(t*pow(alpha, i, p*p) for i, t in enumerate(z)) % (p*p) == 0
assert sum(t*t for t in z) == 359902986320 == 80*p*p
```
