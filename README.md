# hooiwagen

Research toward a uniform quasipolynomial quantum algorithm for **worst-case exact Euclidean SVP** over power-of-two cyclotomic rings, at fixed ring rank, including nonfree modules and arbitrary invariant integral metrics.

**The full uniform algorithm remains unproved.**

[Ramified block transfer](RAMIFIED_BLOCK_TRANSFER.md) gives an exact deterministic classical solver for coefficient SVP and rational-target CVP. For block degree \(m\mid n\), its bound is

\[
(n/m)4^{O(r)}\Delta_m^4\,2^{O(rm)}\operatorname{poly}(S),
\]

where \(\Delta_m\) is the computable residual index after block and ramification constraints. Polylogarithmic \(m\) and \(\log\Delta_m\) give quasipolynomial time at fixed rank. When \(\Delta_m=1\) and \(m\ge2\), a single block contains a shortest vector. This gives \(n^{O(\log^*n)}\) total time on explicitly constructible indecomposable rank-one families with \(\mu/g=\Omega(\log n\,\log^* n)\), where \(\mu\) is minimum squared length and \(g=(\det G)^{1/n}\). A remaining rank-one case asks for a minimum-length relation modulo one exponentially large split prime.

A large odd prime can also be removed when the allowed Fourier coordinates modulo that prime are sufficiently few. A block-energy inequality then certifies that a shortest vector is divisible by the prime. [Split-prime descent](SPLIT_PRIME_DESCENT.md)

[Binary](BINARY_FORM_DESCENT.md) and [mixed-form descent](MIXED_FORM_DESCENT.md) separately give a quasipolynomial quantum rank-one solver for fixed \(\mu/g<\sqrt e\,\exp(2^{-40})\). [Wide-conductor search](WIDE_CONDUCTOR_SEARCH.md) has a conditional bound requiring control of its auxiliary lists.

[Lean](lean/RamifiedBlockTransfer.lean) checks the repeated-root identities and the energy argument for single-block descent. The [exact replay](experiments/ramified_block_transfer.py) implements syndrome DP with backtracking and compares it with brute force. The note proves the algorithm and its total running time.

## Research and replay

- [Research map and current gaps](RESEARCH.md)
- [Published theorem scope](PUBLISHED_BOUNDARY.md)
- [Coefficient reduction](COEFFICIENT_REDUCTION.md)
- [Reproduction instructions](REPRODUCING.md)

To replay the checks with the pinned Lean dependencies, run

```sh
python3 lean/check.py RamifiedBlockTransfer.lean
python3 experiments/ramified_block_transfer.py
```

Each note distinguishes mathematical proofs, finite experiments, Lean-checked statements, and remaining assumptions.
