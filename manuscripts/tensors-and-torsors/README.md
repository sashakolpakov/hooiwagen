# What does a residue remember?

**Cyclotomic towers, tensors and torsors**
Alexander Kolpakov — Advent 2026

[Read the PDF](main.pdf) · [Standalone TeX](main.tex) · [Short tutorial](../../docs/residues.rst)

Why do four expressions give the same remainder modulo 17? Why do exactly two tie for shortest? Follow the same four coefficients through a cyclotomic tower, a tensor product and a translated lattice. The paper assumes elementary linear algebra and complex numbers. Page 2 works out all four weights by substitution. Five exercises come with answers.

Section 8 compares two measured Darmstadt results and explains why a certified shortest vector can miss a contest cutoff. Page 9 gives the scope of the residue checks for dimensions 320, 512 and 1,024. The section closes with a Gaussian-plane example where one lattice translation takes a long representative to the shortest point of its residue fiber. [Darmstadt register](https://github.com/sashakolpakov/hooiwagen/blob/9af71f8d29e05178747b6d129c0b4a6a0cfa9a17/code/experiments/coefficient-prime-panels/darmstadt/submissions/WHOLE-LIST.md)

Edit the [authoritative source](../../notes/manuscript/src/tensors-and-torsors/tensors-and-torsors.tex). The standalone file includes all required TeX. Build it from the repository root.

```sh
python3 code/build_manuscripts.py --title tensors-and-torsors --build
```

[Reader guide and data sources](../../notes/manuscript/guides/tensors-and-torsors.md) · [Quantum introduction](../quantum-readout/README.md) · [All manuscripts](../README.md)
