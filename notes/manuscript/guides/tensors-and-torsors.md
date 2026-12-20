# What does a residue remember?

**Alexander Kolpakov — Advent 2026**

[PDF](../../../manuscripts/tensors-and-torsors/main.pdf) · [Standalone TeX](../../../manuscripts/tensors-and-torsors/main.tex) · [Editable source](../src/tensors-and-torsors/tensors-and-torsors.tex) · [Sphinx tutorial](../../../docs/residues.rst)

## Reading routes

- Sections 1–2 explain why substituting 2 for an eighth root of unity works modulo 17. Page 2 shows how each basis product gets its weight and follows the same four coefficients through the residue and length calculations.
- Sections 3–5 distinguish an outer product from a general tensor and follow a unique translation between any two points in the same fiber. Table 1 lists four representatives. The two shortest tie, and the paper proves that there are no others.
- Sections 6–7 carry the grid to dimension 320 and compare the additive action on representatives with the Galois action on primitive roots.
- Section 8 compares Euclidean lengths and squared lengths on two matched inputs. A fractional midpoint explains why an improvement in a real-valued lower bound may leave the allowed integer points unchanged. Page 9 separates the uniqueness of a supplied label from the existence of a match. A Gaussian-plane example then finds the shortest point of a residue fiber by hand.

## Evidence for section 8

The [comparison and timing records](https://github.com/sashakolpakov/hooiwagen/blob/9af71f8d29e05178747b6d129c0b4a6a0cfa9a17/code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-17/stock-free-hall/ANALYSIS.md#L3584-L3618) measure two stages on previously prepared bases. The [campaign counts](https://github.com/sashakolpakov/hooiwagen/blob/9af71f8d29e05178747b6d129c0b4a6a0cfa9a17/code/experiments/coefficient-prime-panels/darmstadt/submissions/WHOLE-LIST.md) use the public tables captured on 18 December 2026 at 11:04 UTC. The [certified cutoff differences](https://github.com/sashakolpakov/hooiwagen/blob/9af71f8d29e05178747b6d129c0b4a6a0cfa9a17/code/experiments/coefficient-prime-panels/darmstadt/submissions/CERTIFIED-CUTOFF-COMMENTS.csv) identify each input by index and seed. These three links point to the same revision so the comparisons remain reproducible as the tables change.

[Editing and builds](../README.md) · [All manuscripts](../../../manuscripts/README.md)
