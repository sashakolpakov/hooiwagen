# hooiwagen

Research toward a uniform quasipolynomial quantum algorithm for **worst-case exact Euclidean SVP** on integral lattices of fixed small rank over power-of-two cyclotomic rings. The target includes nonfree modules, arbitrary integral bases, and arbitrary invariant integral metrics.

**The full algorithm and its runtime bound remain unproved.** This repository contains mathematical arguments, partial Lean formalizations, exact arithmetic experiments, and counterexamples to proposed methods.

## Current approach

The tensor construction preserves powers of the original trace energy. An explicit QFT-based unitary splits its Galois components while retaining integral compatibility congruences. This operation does not prepare an unknown shortest-vector state.

An audited mathematical normal form reduces promised primitive decision to a short odd integer vector in a rational invariant subspace. It preserves field rank, bounds the energy's condition number by 101, and gives a polynomial radius. Gaussian seed orbits provide the frame and exact parity encoding. The missing step is a quasipolynomial quantum search respecting both energy and integer compatibility. A separate decision-to-search reduction supplies recovery. An [exact block-pruning solver](BLOCK_ENERGY_PRUNING.md) now handles a certified subclass; the general search remains open.

Start with:

- [Research map and status](RESEARCH.md)
- [Primitive-coset problem](PRIMITIVE_COSET.md)
- [Decision-to-search reduction](PRIMITIVE_VALUE_RECOVERY.md)
- [Tensor/QFT splitting](TENSOR_QUANTUM_SPLIT.md)
- [Conditioned exact odd-code normal form](CONDITIONED_ODD_CODE.md)
- [Exact parity from logarithmically many seeds](EXACT_PARITY_MODULE_GENERATION.md)
- [Published theorem scope and pinned setup](PUBLISHED_BOUNDARY.md)

## Replay

From the repository root:

```sh
python3 experiments/tensor_etale.py
python3 experiments/tensor_quantum_split.py
python3 experiments/tensor_product_trace_bound.py
python3 experiments/block_energy_pruning.py
```

These check finite algebraic identities and certificates; they do not execute the sought SVP algorithm. Individual notes distinguish exact rational checks, numerical discovery, mathematical proofs, and Lean-checked statements. The normal form and decision-to-search reduction are mathematical proofs; [canonical scalar transport](CANONICAL_CONDITIONED_MODULE.md) has a focused Lean audit. The [odd-dual boundary](ODD_DUAL_TRANSFERENCE_BOUNDARY.md) excludes a proposed low-degree SOS shortcut; it does not refute the target algorithm.

Large upstream checkouts, toolchains, and build caches are excluded. The Lean 4.34.1 and 4.35.0 checks use separate pinned setups; see [reproduction instructions](REPRODUCING.md) for dependencies and path overrides. This is not a one-command Lean build.
