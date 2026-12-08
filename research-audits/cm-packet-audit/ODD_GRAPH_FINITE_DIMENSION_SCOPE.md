# A finite size for a meaningful prime-three acquisition test

At ring degree **512**, the uniform prime-three graph distribution in [the six/22 construction](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md) satisfies all its distance, connectivity and scalar-automorphism hypotheses with probability greater than **\(1-2^{-147}\)**. This is an exact counting bound. It does not certify the distance of a particular software-generated fixture, or the success of a Gram-based selector.

Let \(n=512\), \(q=3^{n/2}\), and sample the first CRT slope \(t\) uniformly from \(\mathbb F_q^*\); the second slope is \(-t^{-1}\). A nonzero two-track ternary word determines at most one such parameter if it satisfies the graph. Consequently the number of parameters admitting a nonzero word of weight at most 36 is bounded by
\[
 B=\sum_{j=1}^{36}\binom{1024}{j}2^j.
\]
The exclusions for a slope of only one exponent parity and for \(t^2\) being a scalar root contribute at most \(2\cdot3^{128}\) and \(2048\), respectively. Direct integer arithmetic gives
\[
 2^{147}\bigl(B+2\cdot3^{128}+2048\bigr)<3^{256}-1.
\]
Here
\[
 B=237126824487568969948888463349949685460559212424738963923258306103451974881280.
\]
The inequality can be replayed without floating point:

```python
from math import comb
n = 512
bad = sum(comb(2*n, j) * 2**j for j in range(1, 37))
bad += 2 * 3**(n//4) + 4*n
assert (bad << 147) < 3**(n//2) - 1
```

Combine the odd graph with the fixed doubly even binary graph of distance eight. Every surviving lattice is even unimodular of ordinary dimension 1024. Its squared minimum is six and its complete first shell consists of the 2,048 signed numerator axes. Those words all lie in the distinguished sublattice \(3A\); every nonzero word of squared energy below \(d_3/6\) also does. The parent is ordinarily indecomposable and its marked linear automorphisms are scalar. These implications use the existing construction proof, not a new algorithm for the minimum.

By contrast, the degree-16 and degree-32 controls cannot have odd distance greater than 36: they are systematic codes of lengths 32 and 64 with respective dimensions 16 and 32, so the elementary Singleton bound gives distances at most 17 and 33. Their membership successes therefore cannot test the high-distance implication, regardless of how accurately their minima are computed.

For a separate finite pilot, a time-capped supplier can receive only a scrambled Gram, output its complete list of proposed columns before the native membership check, and count both successes and unsuccessful work. A deterministic hash-expanded seed supplies a reproducible fixture; the counting theorem concerns the ideal uniform distribution and is not a proof about that fixed seed. No exact distance claim or actual acquisition result for degree 512 is established by this note.
