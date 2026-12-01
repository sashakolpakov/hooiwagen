# hooiwagen

Research toward a uniform quasipolynomial quantum algorithm for **worst-case exact Euclidean SVP** on integral lattices of fixed small rank over power-of-two cyclotomic rings, including nonfree modules and arbitrary invariant integral metrics.

**The full algorithm and its uniform total runtime remain unproved.** This repository contains mathematical proofs, partial Lean formalizations, exact-arithmetic replays, and counterexamples to proposed methods.

[Binary-form descent](BINARY_FORM_DESCENT.md) gives quasipolynomial quantum bounded search at ring rank one when the squared threshold satisfies \(B/\operatorname{nd}(L)^2\le c<\sqrt e\), for fixed \(c\). Rank two is covered with \(\operatorname{nd}_{\min}(L)\) in that condition. A short integral auxiliary form vanishes on every feasible vector; its linear factors give actual child lattices with the original energy.

[Wide-conductor search](WIDE_CONDUCTOR_SEARCH.md) studies larger conductor jumps, projected directions, and interpolation. Its uniform total bound still requires control of the auxiliary lists. Unrestricted determinant ratios and higher fixed ring ranks remain open.

[BinaryFormDescent.lean](lean/BinaryFormDescent.lean) verifies dyadic AM–GM, the integral-norm vanishing gate, and witness descent to supplied field lines. It does **not** formalize construction of the auxiliary form, factorization, determinant estimates, or runtime.

## Research and replay

- [Research map and current gaps](RESEARCH.md)
- [Published theorem scope](PUBLISHED_BOUNDARY.md)
- [Coefficient reduction](COEFFICIENT_REDUCTION.md)
- [Reproduction instructions](REPRODUCING.md)

With the pinned Lean dependencies installed:

```sh
python3 lean/check.py BinaryFormDescent.lean
```

Each note distinguishes mathematical proofs, finite experiments, Lean-checked statements, and remaining assumptions.
