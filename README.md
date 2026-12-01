# hooiwagen

Research toward a uniform quasipolynomial quantum algorithm for **worst-case exact Euclidean SVP** on integral lattices of fixed small rank over power-of-two cyclotomic rings. The target includes nonfree modules, arbitrary integral bases, and arbitrary invariant integral metrics.

**The full algorithm and its runtime bound remain unproved.** This repository contains mathematical arguments, partial Lean formalizations, exact arithmetic experiments, and counterexamples to proposed methods.

## Current approach

Every input reduces to one coefficient-norm submodule of the same ring rank. A classical algorithm solves it in time polynomial in the input length and the number of attainable cosets in its largest table at the minimum. This number can grow exponentially. At rank one, a detectable conductor isometry gives an exact degree-halving step. [Reduction](COEFFICIENT_REDUCTION.md) · [Coset algorithm](COEFFICIENT_TREE.md) · [Conductor fold](CONDUCTOR_FOLD.md)

An audited normal form preserves field rank and exact integer compatibility while bounding the ambient metric condition by 101. [Ramified shell search](RAMIFIED_SHELL.md) solves a certified class of strongly coupled primitive problems, including nonfree modules. Lean proves exact transport and the search equivalence. [Robust moment recovery](ROBUST_MOMENT_RECOVERY.md) needs only noisy bounded finite-temperature expectations; Lean verifies its precision threshold. Producing those normalized expectations in an occupied minimum coset remains open. Decision-to-search supplies recovery once decision is solved.

The [total-cost proof plan](TOTAL_COOLING_BOUND.md) now gives a coherent warm start and an \(O(\log D)\) relative-cooling schedule. The missing step is sufficient total short-vector mass. A verified adaptive descent would also suffice, with independent retries whose costs add.

The [two-reflection proposal](ANCHOR_GREEN_PROPOSAL.md) starts from a known lattice point, measures every walk outcome, and retains verified improvements. Its fixed length distribution dominates the earlier inverse proposal. A finite nonfree \(23\to19\) transition is certified; the uniform hitting bound remains unproved. The separate [character oscillator](CHARACTER_OSCILLATOR.md) has proved warm initialization, finite encoding and conditional simulation bounds.

Start with:

- [Research map and status](RESEARCH.md)
- [Primitive-coset problem](PRIMITIVE_COSET.md)
- [Decision-to-search reduction](PRIMITIVE_VALUE_RECOVERY.md)
- [Tensor/QFT splitting](TENSOR_QUANTUM_SPLIT.md)
- [Conditioned exact odd-code normal form](CONDITIONED_ODD_CODE.md)
- [Symbolic responses and the Lean window proof](SYMBOLIC_RESPONSES.md)
- [Published theorem scope and pinned setup](PUBLISHED_BOUNDARY.md)

## Replay

From the repository root:

```sh
python3 experiments/tensor_etale.py
python3 experiments/tensor_quantum_split.py
python3 experiments/tensor_product_trace_bound.py
python3 experiments/block_energy_pruning.py
python3 experiments/weak_scalar_collapse.py
python3 experiments/ramified_shell.py
python3 experiments/periodic_response.py
python3 experiments/quartic_response.py
python3 experiments/response_phase_channel.py
```

These check finite algebraic identities and certificates; they do not execute the sought SVP algorithm. Individual notes distinguish exact rational checks, numerical discovery, mathematical proofs, and Lean-checked statements. The normal form and decision-to-search reduction are mathematical proofs; [canonical scalar transport](CANONICAL_CONDITIONED_MODULE.md) has a focused Lean audit. The [odd-dual boundary](ODD_DUAL_TRANSFERENCE_BOUNDARY.md) excludes a proposed low-degree SOS shortcut; it does not refute the target algorithm.

Large upstream checkouts, toolchains, and build caches are excluded. The Lean 4.34.1 and 4.35.0 checks use separate pinned setups; see [reproduction instructions](REPRODUCING.md) for dependencies and path overrides. This is not a one-command Lean build.
