# Lattice algorithms — Advent 2026

**Alexander Kolpakov — Advent 2026**

Proofs and research toward exact shortest- and closest-vector algorithms for integral lattices and fixed-rank modules over power-of-two cyclotomic fields.

The current working manuscript proves ordinary integral unit/summand recovery, complete affine balls at every fixed multiple of the least canonical slope in every fixed native rank, and an all-input \(o_r(n)\) length approximation. Every fixed-rank input also has a same-rank Euclidean reduction with one split-prime check. **The required exact optimizer at binary prime height, and unrestricted exact SVP, remain open.** The asymptotic results are not practical-performance benchmarks. See the [current results and remaining gap](notes/advent-2026-working/RESULTS_AND_REMAINING_GAP.md).

| Manuscript | PDF | TeX | Content |
| --- | --- | --- | --- |
| [Integral metrics, tensor tags, and exact lattice readout](manuscripts/reference/README.md) | [PDF](manuscripts/reference/main.pdf) | [TeX](manuscripts/reference/main.tex) | The 47-chapter working reference: integral metrics, exact readout, bounded-radius algorithms and approximation. |
| [Small Carries, Large Moduli](manuscripts/small-carries/README.md) | [PDF](manuscripts/small-carries/main.pdf) | [TeX](manuscripts/small-carries/main.tex) | Structured gadget and ideal decoding, with complete proofs and hardness boundaries. |
| [Reference Theory for Exact Lattice Decoding](manuscripts/decoding-theory/README.md) | [PDF](manuscripts/decoding-theory/main.pdf) | [TeX](manuscripts/decoding-theory/main.tex) | Extended subfield, ideal, module and code theory underlying the structured decoders. |
| [Power Gadgets](manuscripts/power-gadgets/README.md) | [PDF](manuscripts/power-gadgets/main.pdf) | [TeX](manuscripts/power-gadgets/main.tex) | Short announcement of arbitrary-modulus gadgets and tensor extensions. |
| [Dyadic Cyclotomic Ideals](manuscripts/dyadic-ideals/README.md) | [PDF](manuscripts/dyadic-ideals/main.pdf) | [TeX](manuscripts/dyadic-ideals/main.tex) | Short announcement of exact ideal decoding under measured width conditions. |
| [Code Lattices Without Coordinates](manuscripts/code-lattices/README.md) | [PDF](manuscripts/code-lattices/main.pdf) | [TeX](manuscripts/code-lattices/main.tex) | Recovery of hidden code-lattice structure from Gram data under the stated hypotheses. |
| [What Can You Read from a Quantum Computation?](manuscripts/quantum-readout/README.md) | [PDF](manuscripts/quantum-readout/main.pdf) | [TeX](manuscripts/quantum-readout/main.tex) | A standalone introduction to quantum computation and readout. |
| [Inside a Random Principal Ideal](manuscripts/random-principal-ideals/README.md) | [PDF](manuscripts/random-principal-ideals/main.pdf) | [TeX](manuscripts/random-principal-ideals/main.tex) | Distribution-specific recovery of complete shortest shells in principal ideals. |
| [Values and Lines in Short Cyclotomic Lattice Balls](manuscripts/cyclotomic-balls/README.md) | [PDF](manuscripts/cyclotomic-balls/main.pdf) | [TeX](manuscripts/cyclotomic-balls/main.tex) | Bounded unary balls, Hermitian values and half-field line readout. |
| [Reading a Cyclotomic Filter from Its Ideal](manuscripts/cyclotomic-filters/README.md) | [PDF](manuscripts/cyclotomic-filters/main.pdf) | [TeX](manuscripts/cyclotomic-filters/main.tex) | Reconstruction of a promised cyclotomic tower and its decoding bounds. |

- [Manuscripts](manuscripts/README.md): source/build instructions, releases and historical editions.
- [Notes](notes/README.md): working chapter sources, proof notes, audits and unresolved approaches.
- [Code and saved evidence](code/README.md): implementations and frozen experiments, separately scoped from proofs.
- [Formalization](formalization/README.md): Lean developments and verification records.
- [References](references/README.md): external-source metadata and verification wrappers.

The [original path manifest](notes/REPOSITORY_LAYOUT.json) and [publication cleanup map](notes/manuscript/PUBLICATION_LAYOUT.json) record former locations and original hashes. Git history preserves all integrated branch commits. The directory changes did not run mathematical experiments.
