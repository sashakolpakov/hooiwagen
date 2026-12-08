# Radial readout can be exponential on an actual compiler output

This calculation concerns a specified candidate preparation and test. It is not a lower bound for quantum SVP, nor for algorithms using the algebraic structure of the input. The source examples here have explicit, easily found shortest vectors.

Let k=2^j>=8, n=2k^2, R=Z[X]/(X^n+1), and B=k^2+1. Take the coefficient ideal L=(k+X)R. For any integral u, the signed shift is an isometry, so

\[
 \|(k+X)u\|\ge(k-1)\|u\|.
\]

If q0(u)>=2 then q0((k+X)u)>=2(k-1)^2>B. Hence the entire nonzero source ball through B is the 2n signed rotations of k+X, all on the sphere q0(x)=B. Apply the actual dyadic compiler with membership row U=(k+X)^{-1}. Its separation and ordered-grade bounds show that its entire nonzero graph ball below T0 consists precisely of the unique intended lifts of these words. The modulus can be chosen numerically polynomial in n: the source index has n-th root at most k+1, and all other compiler bounds here are polynomial. [Compiler](../../../DYADIC_GRAPH_LIFT.md)

Grant a proposal even the correct input-coordinate sphere q0(x)=B, uniform preparation on it, and a free computation of the cheapest completion e=center_Q(Hx). There are at least

\[
 C=2^B\binom nB
\]

points on the sphere, just by choosing B coordinates equal to +1 or −1. Only 2n candidates yield an affordable nonzero graph word. Thus its success probability is at most 2n/C. Since B=n/2+1,

\[
 p\le 2^{-3n/2+O(\log n)}.
\]

Repeated independent preparation and measurement needs order 1/p trials for constant success. Standard amplitude amplification of this preparation and affordability test has order 1/sqrt(p) iterations. Both costs are exponential in n, even with the stated free completion. This prices that particular access strategy; the input-dependent preparation or a different global operation may do better. It does not lower-bound every circuit allowed to inspect H.

| k | n | B | Exact lower bound on 1/p | Square-root scale at least |
|---:|---:|---:|---:|---:|
| 8 | 128 | 65 | 2^181 | 2^90 |
| 16 | 512 | 257 | 2^754 | 2^377 |
| 32 | 2048 | 1025 | 2^3055 | 2^1527 |

These powers follow by exact integer evaluation of C/(2n), not floating-point sampling.

For an accompanying negative source use L'=(k+X+X^2)R at the same B. Its generator has energy B+1, while every q0(u)>=2 gives q0((k+X+X^2)u)>=2(k-2)^2>B. Its compiler ball is empty off zero. Choose one common sufficiently large dyadic modulus valid for both compilations. A normalized affordability mean distinguishes the two inputs by an exponentially small amount. This does not require exponentially many **precision bits**: the sphere has at most 2^B(\(\sum_{z\in\mathbb Z}2^{-z^2}\))^n≤2^B3^n points, so O(n) bits of absolute precision suffice to distinguish the positive mean from zero. It requires exponentially many ordinary samples, or an independently justified scalar evaluator whose cost is polynomial in those bits. Such an evaluator is not furnished by state preparation alone.

The distinction is exactly the one needed when proposing a quantum aggregate for the last modulus bit: an efficiently computed predicate and a superposition containing the desired answer do not bound its extraction cost. [Unrestricted last-bit interface](../../../LAST_BIT_COMPILER_SVP.md) · [Grover search](https://arxiv.org/abs/quant-ph/9605043) · [Amplitude amplification](https://arxiv.org/abs/quant-ph/0005055)
