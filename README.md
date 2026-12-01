# hooiwagen

Research toward quasipolynomial quantum **worst-case exact Euclidean SVP** at fixed rank over power-of-two cyclotomic rings.

[Dyadic graph reduction](DYADIC_GRAPH_LIFT.md) sends every integral invariant instance, including nonfree modules, deterministically to a free unit graph \(\Gamma_H(Q)\) at the same conductor and twice the ring rank. Its input-bit cost is polynomial at fixed rank, including the bits of the dyadic modulus \(Q\). An exact integral Hadamard step halves the modulus and all energies. Repeating such steps with quasipolynomial **total** cost remains open. [Coefficient reduction](COEFFICIENT_REDUCTION.md) supplies the preceding metric reduction.

For the rank-one ideal given by one congruence at a split prime of size \(2^{n/4+O(1)}\), there are two exact search bounds.

- [Explicit four-list search](REPRESENTATION_JOIN.md) gives randomized classical exact SVP in \(2^{0.1814n+o(n)}\operatorname{poly}(S)\) work and memory.
- [Decoder-free quantum search](AFFINE_PHASE_BRIDGE.md) gives \(2^{0.215n+o(n)}\operatorname{poly}(S)\) gates and polynomial space. Quasipolynomial prescribed-syndrome long-word preparation is also proved. Efficient short-state preparation and sufficient probability at the exact minimum remain open.

An [explicit cyclotomic transformation](CYCLOTOMIC_SIMILITUDE.md) can remove many modulus bits in one exact step. It gives a quasipolynomial total bound when the remaining numerical modulus is polylogarithmic. **The full uniform algorithm remains unproved.** [Ramified block transfer](RAMIFIED_BLOCK_TRANSFER.md) and [orbit projection](ORBIT_PROJECTION_BOUND.md) give additional sufficient conditions.

[Research map](RESEARCH.md) · [Theorem scope](PUBLISHED_BOUNDARY.md) · [Reproduction instructions](REPRODUCING.md)

Replay the checks with the pinned dependencies.

```sh
python3 lean/check.py DyadicGraphLift.lean CyclotomicFold.lean
python3 experiments/dyadic_graph_lift.py
```

Notes distinguish mathematical proofs, Lean checks, and finite replays.
