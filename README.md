# hooiwagen

Research toward quasipolynomial quantum **worst-case exact Euclidean SVP** for integral, fixed-rank modules over power-of-two cyclotomic rings, including nonfree modules and arbitrary invariant metrics. **The full uniform algorithm remains unproved.**

Every input reduces to a free dyadic graph at the same conductor and twice the rank. Exact scalar folds remove modulus factors; controlling total recursive cost remains open. [Graph reduction](DYADIC_GRAPH_LIFT.md) · [Scalar folds](CYCLOTOMIC_SIMILITUDE.md)

At rank one, a chain of detected conductor isometries gives polynomial-time exact search. Artificial splits also give safe cuts when the isometry test fails. Counting nonzero integral child vectors certifies a single half-degree child on a growing family whose metric fails the isometry test at every level. The resulting exact search takes polynomial time. [Exact fold](CONDUCTOR_FOLD.md) · [Artificial splits](ARTIFICIAL_SYMMETRY_CUTS.md) · [Integral child certificate](INTEGRAL_ROW_FOLD.md)

A deterministic exact search constructs dual probes down the coefficient tower. It takes $n^{O_r(1+\Gamma)}\operatorname{poly}(S)$ time, where $\Gamma$ is the largest product of adjacent squared frame radii. The algorithm tests any proposed bound on $\Gamma$ from the input. [Pairing search](PAIRING_SEARCH.md)

An exact support solver handles $H\equiv H_0\pmod{Q/t}$ with $H_0$ in a degree-$m$ subfield. At fixed rank, polylogarithmic $m,t$ give total quasipolynomial cost, without enumerating the residues. For $H=I+MP$ and $Q=M^2$, searching the difference $(e-x)/M$ gives polynomial total time for scalar $P$, including dense witnesses. [Block support](BLOCK_SUPPORT_SEARCH.md) · [Difference search](WEIGHTED_GRAPH_STRIP.md)

Typical rank-one prime ideals require $\Omega(n/\log n)$ real coefficient support under **every scalar-equivariant coefficient isometry** into signed $n$-cycles, including extensions and multiple copies. [Orbit-profile rigidity](ORBIT_PROFILE_RIGIDITY.md)

For the native single-prime family $p=2^{n/4+O(1)}$, bounded-error exact quantum search uses $2^{(.15320+o(1))n}$ gates without QRAM. [Quantile join](QUANTILE_JOIN.md)

Lean checks selected algebraic, energy and transport lemmas; mathematical notes and finite replays state their separate scopes. [Reproduction](REPRODUCING.md) · [Research map](RESEARCH.md) · [Released theorem scope](PUBLISHED_BOUNDARY.md)
