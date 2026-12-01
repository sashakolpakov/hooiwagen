# hooiwagen

Research toward a uniform quasipolynomial quantum algorithm for **worst-case exact Euclidean SVP** at fixed rank over power-of-two cyclotomic rings, including nonfree modules and arbitrary invariant integral metrics.

**The full uniform algorithm remains unproved.** [Coefficient reduction](COEFFICIENT_REDUCTION.md) preserves exact minimizers.

[Ramified block transfer](RAMIFIED_BLOCK_TRANSFER.md) proves deterministic coefficient SVP/CVP with total cost
\[
 (n/m)4^{O(r)}\Delta_m^4\,2^{O(rm)}\operatorname{poly}(S).
\]
Here \(\Delta_m\) is a computable residual index. When \(\Delta_m=1\) and \(m\ge2\), ordinary SVP reduces to one block. This yields polynomial and \(n^{O(\log^*n)}\) algorithms on constructible indecomposable families with unbounded minimum-to-determinant ratios. [Split-prime descent](SPLIT_PRIME_DESCENT.md) strengthens the index bound.

[Orbit projection](ORBIT_PROJECTION_BOUND.md) proves a factorization-free scalar-division certificate for every modulus and rank. Its criterion can be checked from an integer basis and an upper bound for the child minimum.

[Affine phase bridge](AFFINE_PHASE_BRIDGE.md) gives quasipolynomial preparation of prescribed-syndrome long-word states, with ideal centered energy \(\Theta(n^2)\). It also proves a **total** \(2^{0.215n+o(n)}\operatorname{poly}(S)\) quantum exact-search bound on the native one-prime family. Quasipolynomial short-state preparation and a minimum-mass guarantee remain open.

[Binary](BINARY_FORM_DESCENT.md) and [mixed-form descent](MIXED_FORM_DESCENT.md) give separate constant-ratio rank-one solvers. [Wide-conductor search](WIDE_CONDUCTOR_SEARCH.md) remains conditional.

## Research and replay

[Research map](RESEARCH.md) · [Theorem scope](PUBLISHED_BOUNDARY.md) · [Reproduction instructions](REPRODUCING.md)

Replay the checks with the pinned dependencies.

```sh
python3 lean/check.py RamifiedBlockTransfer.lean OrbitProjectionBound.lean AffinePhaseBridge.lean
python3 experiments/ramified_block_transfer.py
```

Notes distinguish mathematical proofs, Lean checks, and finite replays.
