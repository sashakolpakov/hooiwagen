# hooiwagen

Research toward a uniform quasipolynomial quantum algorithm for **worst-case exact Euclidean SVP** on integral lattices of fixed small rank over power-of-two cyclotomic rings. Inputs include nonfree modules, arbitrary integral bases, and arbitrary invariant integral metrics.

**The full algorithm and its uniform total runtime remain unproved.** This repository contains mathematical proofs, partial Lean formalizations, exact-arithmetic replays, and counterexamples to proposed methods.

Every input reduces to one coefficient-norm submodule of the same ring rank. Exact dynamic programming on its boundary cosets has a proved runtime depending on the largest active table. That table can be exponential. [Coefficient reduction](COEFFICIENT_REDUCTION.md) · [Coset algorithm](COEFFICIENT_TREE.md)

A classical recursion halves the conductor degree and uses only rank-one and rank-two modules after the first edge. Its total cost depends on how many directions contain short vectors in two-coordinate projections. Evaluating even one arbitrarily prescribed boundary response can encode exact closest vector on a parent with a known shortest generator. [Direction search](CONDUCTOR_DIRECTIONS.md) · [Prescribed responses](PRESCRIBED_RESPONSE.md)

Other proved cases include bounded Hermitian content slack and rank-one conductor isometries. A separate quantum walk starts at a known lattice point and tests for improvements. Its worst-case success probability remains open. [Polarization decoding](POLARIZATION_DECODING.md) · [Conductor folds](CONDUCTOR_FOLD.md) · [Quantum walk](ANCHOR_GREEN_PROPOSAL.md)

## Research and replay

- [Research map and current gaps](RESEARCH.md)
- [Primitive-coset formulation](PRIMITIVE_COSET.md)
- [Total-cost ledger](TOTAL_COOLING_BOUND.md)
- [Published theorem scope](PUBLISHED_BOUNDARY.md)

With the pinned Lean dependencies installed, the following command checks the direction and response lemmas.

```sh
python3 lean/check.py ConductorDirections.lean ConductorResponse.lean
```

[Reproduction instructions](REPRODUCING.md) specify toolchains, dependencies, and path overrides. Each note distinguishes mathematical arguments, finite experiments, Lean-checked statements, and remaining assumptions.
