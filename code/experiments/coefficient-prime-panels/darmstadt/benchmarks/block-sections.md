# Two coefficient classes on the official rank-512 and rank-1024 ideals

For a word represented by a polynomial of degree below $n$, mark the residues of its nonzero coefficient positions modulo $k$. This benchmark asks whether a word meeting the organizer’s Approx-SVP length threshold can occupy at most two of those residue classes. A class contains $d=n/k$ coefficients. The integer coefficients have unrestricted signs and sizes. [Official input and threshold verifier](rank_scaling.py)

Every official Approx-SVP qualifying word uses **at least three coefficient classes modulo 16 in rank 512, and at least three modulo 32 in rank 1024**. These conclusions cover the actual shortest vectors because the certified existence caps (59,693,656 and 115,629,375 respectively) are below the organizer’s Approx-SVP thresholds. A dense qualifying word remains possible in each ideal. [Packing caps](rank_scaling.py) · [Section measurements](block-sections.json)

| Rank | Positions per class | Modulus | Pair supports | Relative separations | Squared Approx-SVP cap | Certified squared lower in every section | Wall |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | 16 | 32 | 496 | 16 | 274,772,303,847 | ≥ 2^257 | 34.8 s |
| 1,024 | 16 | 64 | 2,016 | 32 | 1,098,602,858,018 | ≥ 2^578 | 189.1 s |
| 512 | 32 | 16 | 120 | 8 | 274,772,303,847 | ≥ 2^156 | 298.1 s |
| 1,024 | 32 | 32 | 496 | 16 | 1,098,602,858,018 | ≥ 2^59 | 232.8 s |

The rank-1024 run with 32 positions per class used the rounded-evaluation certificate below. On the same first two separations the exact section basis took 87.0 s and 93.0 s. The auxiliary certificates took 13.2 s and 13.1 s. Both certified exclusion at the same requested cap. The wall times include reading the cached official HNF, checks and basis reduction on a shared host.

Multiplication by $X$ is a signed cyclic shift in the ring defined by $X^n=-1$. It preserves both the ideal and the Euclidean norm. For any two occupied classes, start at the endpoint of the shorter circular gap and shift it to zero. The other class is then $j$ with $1\le j\le k/2$. A single occupied class is contained in such a pair. Every word in the resulting section has the form $f(X^k)+X^j g(X^k)$, where both polynomials have degree below $d$. The two coefficient sets are disjoint, so the Euclidean norm in these $2d$ coordinates is exactly the original norm.

The official Hermite normal form (HNF) gives one modular equation modulo $P$. Its coefficient at position zero is 1. Each section therefore has index $P$ in its $2d$-dimensional integer coordinate space. In the direct method the verifier reduces the section basis for each separation $j$, then checks all rows against the modular equation and checks that the absolute determinant equals $P$. If $q_i$ are the squared row lengths, every squared Gram–Schmidt length is at least $P^2\min_i q_i/\prod_i q_i$. Indeed their product is $P^2$ and the other factors are each at most their original squared row length. A nonzero integral combination has a last nonzero coefficient of absolute value at least one, so the smallest Gram–Schmidt length bounds its norm from below. If this bound is too small, the verifier checks each squared Gram–Schmidt length by interval Cholesky at 256-bit precision. [Verifier](block_sections.py) · [Measurements](block-sections.json)

The optional rounded-evaluation check uses an auxiliary lattice of dimension $m+1$, where $m=2d$. For a fixed multiplier $u$, write $c_i=u a^{e_i}\bmod P$ at the selected exponents and round $N c_i/P$ to the nearest integer $b_i$. Here $a$ is the evaluation root and $N=2^{34(m+1)}$. If $z$ meets the original equation, $t=\sum_i c_i z_i/P$ is an integer. Its lift $(z,e)$, with $e=\sum_i b_i z_i-Nt$, satisfies $e^2\le m\|z\|^2/4$ by the rounding bound and Cauchy–Schwarz. The verifier checks the determinant $N$ and every defining congruence of the auxiliary basis. A squared-minimum lower bound $L$ there gives the rigorous original lower bound $\lceil 4L/(m+4)\rceil$. The multiplier is chosen deterministically from a public seed.

### How many projected states can these two tests discard?

Suppose a full-basis enumeration has $d$ remaining orthogonal Gram–Schmidt coordinates. Write $V$ for the rational span of its other basis rows, $H=V\cap\mathbb Z^n$, and $\pi$ for orthogonal projection onto $V^\perp$. Consider the ordinary squared norm and one weighted squared norm whose nonnegative weights sum to at most $n$. In these axes let $Q$ have diagonal entries $\max(1,w_i)$. A state with $Q$-grade at most the squared cap $B$ passes both tests. Counts below identify a state with its negative and include zero. They concern projected states; a completion in the original ball requires a separate check.

When evaluation on $H$ is onto $\mathbb Z/P$, we have $\pi I=\pi\mathbb Z^n$: one can cancel the evaluation of any integer lift using an element of $H$. Choose $d$ independent projections of coordinate vectors and give each an independent uniform integer coefficient in $[-k,k]$. Their sums are distinct. The covariance is at most $k(k+1)/3$ times the identity because the projection of the selected coordinate axes is a contraction. Since $\operatorname{tr}Q\le n+d$, Markov's inequality leaves at least $(2k+1)^d/4$ states up to sign whenever $2k(k+1)(n+d)\le3B$.

For a general image index $h=[\mathbb Z/P:\operatorname{eval}(H)]$, put $\Gamma=\pi I$. Then $[\pi\mathbb Z^n:\Gamma]=h$ and $\det\Gamma=P/\operatorname{covol}(I\cap V)\le h$: the ambient projected lattice contains $d$ independent projected unit vectors of volume at most one. Some translate of the half-radius ellipsoid $Q(x)\le B/4$ contains at least its volume divided by $\det\Gamma$ lattice points, by averaging over a fundamental cell. Subtracting the lexicographically least of these points yields the same number of distinct states up to sign in $Q(x)\le B$. If $s$ weights exceed one, the arithmetic–geometric mean inequality gives $\det Q\le(n/s)^s$, with empty product one. Thus the sign-identified state count is at least
\[
\frac{\operatorname{vol}(\mathbb B_d)(B/4)^{d/2}}
     {\det\Gamma\sqrt{\max_{0\le s\le d}(n/s)^s}}.
\]
The bound applies to the chosen physical projection. A determinant computed from prefix rows requires a basis of the entire lattice $I\cap V$. Additional pruning or an early exit changes the traversal count.

With $d=n/2$ and onto evaluation, the volume calculation gives more than $2^{3967}$ and $2^{8194}$ states at the respective rank-512 and rank-1024 board caps. The cube calculation gives more than $2^{3965}$ and $2^{8189}$. For the volume bound, image index $h$ alone reduces the guarantee by at most that factor. Run `python3 flag_budget.py` to verify the rational-power calculations, including the smaller packing caps. [Arithmetic verifier](flag_budget.py) · [Budgets](block-sections.json)

From the benchmark directory, run with python-flint installed. The input cache is shared with the ordinary rank-scaling verifier.

```sh
python3 block_sections.py --n 512 --d 16 --input-dir /tmp/darmstadt-high --output /tmp/rank512-pair16.json
python3 block_sections.py --n 1024 --d 16 --input-dir /tmp/darmstadt-high --output /tmp/rank1024-pair16.json
python3 block_sections.py --n 512 --d 32 --input-dir /tmp/darmstadt-high --output /tmp/rank512-pair32.json
python3 block_sections.py --n 1024 --d 32 --rounded --input-dir /tmp/darmstadt-high --output /tmp/rank1024-pair32.json
```
