# hooiwagen

Research toward a uniform quasipolynomial quantum algorithm for **worst-case exact Euclidean SVP** on integral lattices of fixed small rank over power-of-two cyclotomic rings, including nonfree modules and arbitrary invariant integral metrics.

**The full algorithm and its uniform total runtime remain unproved.** This repository contains mathematical proofs, partial Lean formalizations, exact-arithmetic replays, and counterexamples to proposed methods.

At ring rank one, write \(\mu\) for the minimum squared length and \(g=(\det G)^{1/n}\). Exact SVP has a quasipolynomial quantum algorithm whenever \(\mu/g\le c\) for fixed \(c<\sqrt e\,\exp(2^{-40})\). Restricting scalars and constructing a short integral form gives a finite list of child lattices. Rank two admits the pure-form bound \(\mu/\operatorname{nd}_{\min}(L)^2\le c<\sqrt e\). [Binary forms](BINARY_FORM_DESCENT.md) · [Mixed forms and curve recovery](MIXED_FORM_DESCENT.md)

[Wide-conductor search](WIDE_CONDUCTOR_SEARCH.md) studies larger conductor jumps, projected directions, and interpolation. Its uniform total bound still requires control of the auxiliary lists. Unrestricted determinant ratios and higher fixed ring ranks remain open.

Lean checks dyadic AM–GM, vanishing from an integral norm bound, witness descent, and the coefficient identity used to remove a repeated factor. The notes give the construction, determinant estimates, and running-time proofs. [Binary-form lemmas](lean/BinaryFormDescent.lean) · [Mixed-form lemmas](lean/MixedFormDescent.lean)

## Research and replay

- [Research map and current gaps](RESEARCH.md)
- [Published theorem scope](PUBLISHED_BOUNDARY.md)
- [Coefficient reduction](COEFFICIENT_REDUCTION.md)
- [Reproduction instructions](REPRODUCING.md)

With the pinned Lean dependencies installed, run

```sh
python3 lean/check.py BinaryFormDescent.lean MixedFormDescent.lean
```

Each note distinguishes mathematical proofs, finite experiments, Lean-checked statements, and remaining assumptions.
