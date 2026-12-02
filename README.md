# hooiwagen

Research toward quasipolynomial quantum **worst-case exact Euclidean SVP** for integral, fixed-rank modules over power-of-two cyclotomic rings, including nonfree modules and arbitrary invariant metrics. **The full uniform algorithm remains unproved.**

On the large split-prime scale, logarithmically many correct modular ratios on a long Galois orbit suffice to recover an exact minimum in quasipolynomial time from supplied polynomial-size lists. A separate interpolation algorithm processes denser lists without guessing which entries are correct. The open step is to produce lists with enough agreement from the original lattice. [Projective residue descent](PROJECTIVE_RESIDUE_DESCENT.md) · [Simultaneous interpolation](DENSE_PROJECTIVE_PRICING.md)

Every input reduces to a free dyadic graph at the same conductor and twice the rank. Exact scalar folds remove modulus factors; controlling total recursive cost remains open. [Graph reduction](DYADIC_GRAPH_LIFT.md) · [Scalar folds](CYCLOTOMIC_SIMILITUDE.md)

At rank one, a chain of detected conductor isometries gives polynomial-time exact search. Artificial splits also give safe cuts when the isometry test fails. Counting nonzero integral child vectors certifies a single half-degree child on a growing family whose metric fails the isometry test at every level. The resulting exact search takes polynomial time. [Exact fold](CONDUCTOR_FOLD.md) · [Artificial splits](ARTIFICIAL_SYMMETRY_CUTS.md) · [Integral child certificate](INTEGRAL_ROW_FOLD.md)

For a fixed conductor split, shortest-vector calls at half the field degree can select a lower metric and list both components of a mixed minimum. The parent checks each pair in the original lattice. The resulting tower has quasipolynomial total cost when the component counts at its recursive calls satisfy the stated bounds. A degree-16 replay recovers all 32 minima in a case where both components are necessary. [Metric selection](CONDUCTOR_METRIC_SELECTION.md) · [Component bounds](AFFORDABLE_CONDUCTOR_CUTS.md) · [General listing algorithm](HOMOGENEOUS_SHELL_LISTING.md)

For a supplied graph metric dominating the original one, one closest-vector query and a zero-case test recover a global minimum from its price class. The search can enumerate exactly the classes meeting the projected energy ellipsoid. A graph or totally unimodular presentation on a quotient also suffices when the eliminated directions have short bases and one projected minimum is covered. [Metric price classes](METRIC_PRICE_CLASSES.md) · [Search on a quotient by short directions](SHORT_DIRECTION_QUOTIENT.md)

A deterministic exact search constructs dual probes down the coefficient tower. It takes $n^{O_r(1+\Gamma)}\operatorname{poly}(S)$ time, where $\Gamma$ is the largest product of adjacent squared frame radii. The algorithm tests any proposed bound on $\Gamma$ from the input. [Pairing search](PAIRING_SEARCH.md)

An exact support solver handles $H\equiv H_0\pmod{Q/t}$ with $H_0$ in a degree-$m$ subfield. At fixed rank, polylogarithmic $m,t$ give total quasipolynomial cost, without enumerating the residues. For $H=I+MP$ and $Q=M^2$, searching the difference $(e-x)/M$ gives polynomial total time for scalar $P$, including dense witnesses. [Block support](BLOCK_SUPPORT_SEARCH.md) · [Difference search](WEIGHTED_GRAPH_STRIP.md)

Typical rank-one prime ideals require $\Omega(n/\log n)$ real coefficient support under **every scalar-equivariant coefficient isometry** into signed $n$-cycles, including extensions and multiple copies. [Orbit-profile rigidity](ORBIT_PROFILE_RIGIDITY.md)

For a single split prime $2^{n/4}\le p<2^{n/4+1}$ in the coefficient metric, a two-level search returns an exact shortest vector with bounded error in $2^{(.140412+o(1))n}$ quantum gates and $2^{(.102803+o(1))n}$ space, up to polynomial input and confidence factors. The search enforces the full prime congruence. On a dense family in this range, every cut label passes the exact projected energy test in any $o(n)$ joint coordinates at the even/odd split. [Signed Johnson cap and exact search bound](SIGNED_JOHNSON_JOIN.md) · [Projection bound](JOINT_PROJECTION_BOUND.md)

Lean checks selected algebraic, energy and transport lemmas; mathematical notes and finite replays state their separate scopes. [Reproduction](REPRODUCING.md) · [Research map](RESEARCH.md) · [Released theorem scope](PUBLISHED_BOUNDARY.md)
