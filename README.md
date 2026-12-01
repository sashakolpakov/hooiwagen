# hooiwagen

Research toward a uniform quasipolynomial quantum algorithm for **worst-case exact Euclidean SVP** on integral lattices of fixed small rank over power-of-two cyclotomic rings. The target includes nonfree modules, arbitrary integral bases, and arbitrary invariant integral metrics.

**The full algorithm and its runtime bound remain unproved.** This repository contains mathematical arguments, partial Lean formalizations, exact arithmetic experiments, and counterexamples to proposed methods.

## Current approach

The tensor construction preserves powers of the original trace energy. An explicit QFT-based unitary splits its Galois components while retaining integral compatibility congruences. This operation does not prepare an unknown shortest-vector state.

A mathematical decision-to-search reduction recovers a shortest primitive-coset vector from a future exact decision algorithm, preserving the field, rank bound, and kernel promise. The current decision approach uses tensor and sum-of-squares certificates. Its missing ingredient is a quantitative theorem controlling degree, constraint generation, coefficient sizes, and conditioning using fixed ring rank. The restricted fixed-Gram odd-product cone already has a trace obstruction; broader SOS formulations remain open.

Start with:

- [Research map and status](RESEARCH.md)
- [Primitive-coset problem](PRIMITIVE_COSET.md)
- [Decision-to-search reduction](PRIMITIVE_VALUE_RECOVERY.md)
- [Tensor/QFT splitting](TENSOR_QUANTUM_SPLIT.md)
- [Tensor and SOS certificate route](TENSOR_CERTIFICATE_ROUTE.md)
- [Product-cone trace obstruction](TENSOR_PRODUCT_TRACE_BOUND.md)
- [Published theorem scope and pinned setup](PUBLISHED_BOUNDARY.md)

## Replay

From the repository root:

```sh
python3 experiments/tensor_etale.py
python3 experiments/tensor_quantum_split.py
python3 experiments/tensor_product_trace_bound.py
```

These check finite algebraic identities and certificates; they do not execute the sought SVP algorithm. Individual notes distinguish exact rational checks, numerical discovery, mathematical proofs, and Lean-checked statements. Decision-to-search is proved in mathematical prose, not Lean; the uniform SOS runtime bound remains unproved.

Large upstream checkouts, toolchains, and build caches are excluded. The Lean 4.34.1 and 4.35.0 checks use separate pinned setups; see [reproduction instructions](REPRODUCING.md) for dependencies and path overrides. This is not a one-command Lean build.
