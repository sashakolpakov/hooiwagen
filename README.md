# Lattice algorithms — Advent 2026

**Alexander Kolpakov — Advent 2026**

Proofs and research toward exact shortest- and closest-vector algorithms for integral lattices and fixed-rank modules over power-of-two cyclotomic fields.

The current working manuscript proves ordinary integral unit/summand recovery, complete affine balls at every fixed multiple of the least canonical slope in every fixed native rank, and an all-input \(o_r(n)\) length approximation. Every fixed-rank input also has a same-rank Euclidean reduction with one split-prime check. **The required exact optimizer at binary prime height, and unrestricted exact SVP, remain open.** The asymptotic results are not practical-performance benchmarks. See the [current results and remaining gap](notes/advent-2026-working/RESULTS_AND_REMAINING_GAP.md).

| Manuscript | PDF | TeX | Scope |
| --- | --- | --- | --- |
| Integral Metrics and Exact Lattice Readout | [PDF](manuscripts/advent-2026-working/integral-metrics-and-exact-lattice-readout.pdf) | [TeX](manuscripts/advent-2026-working/integral-metrics-and-exact-lattice-readout.tex) | Advent working manuscript: 47 chapters, unconditional bounded-radius and approximation theorems, and conditional exact-search routes |
| Small Carries, Large Moduli | [PDF](manuscripts/exact-decoding.pdf) | [TeX](manuscripts/exact-decoding.tex) | Main structured-decoding proofs and hardness boundaries |
| Reference Theory for Exact Lattice Decoding | [PDF](manuscripts/dyadic-decoding/dyadic-companion.pdf) | [TeX](manuscripts/dyadic-decoding/dyadic-companion.tex) | Extended ideal/module theory, reductions and limitations |
| Power gadgets | [PDF](manuscripts/power-gadget/power-gadget.pdf) | [TeX](manuscripts/power-gadget/power-gadget.tex) | Short announcement: arbitrary-modulus gadgets and tensor extension |
| Dyadic cyclotomic ideals | [PDF](manuscripts/dyadic-decoding/dyadic-decoding.pdf) | [TeX](manuscripts/dyadic-decoding/dyadic-decoding.tex) | Short announcement: ideal decoding under measured width conditions |
| Code Lattices Without Coordinates | [PDF](manuscripts/hidden-code-lattices/shortest-vectors-without-the-coordinates.pdf) | [TeX](manuscripts/hidden-code-lattices/shortest-vectors-without-the-coordinates.tex) | Hidden code lattices under the stated code and prime hypotheses |
| Quantum computation | [PDF](manuscripts/quantum-computation-intro/quantum-computation.pdf) | [TeX](manuscripts/quantum-computation-intro/quantum-computation.tex) | Expository introduction |
| Inside a Random Principal Ideal | [PDF](manuscripts/random-principal-ideals/inside-a-random-principal-ideal.pdf) | [TeX](manuscripts/random-principal-ideals/paper.tex) | Distribution-specific shortest-shell recovery |
| Values and Lines in Short Cyclotomic Lattice Balls | [PDF](manuscripts/hybrid-trace-line/hybrid-trace-line.pdf) | [TeX](manuscripts/hybrid-trace-line/paper.tex) | Bounded unary balls and their exact readout |
| Reading a Cyclotomic Filter from Its Ideal | [PDF](manuscripts/hidden-trinomial-tower/reading-cyclotomic-filters.pdf) | [TeX](manuscripts/hidden-trinomial-tower/reading-cyclotomic-filters.tex) | Structured tower theorem and its resource limits |

- [Manuscripts](manuscripts/README.md): source/build instructions, releases and historical editions.
- [Notes](notes/README.md): working chapter sources, proof notes, audits and unresolved approaches.
- [Code and saved evidence](code/README.md): implementations and frozen experiments, separately scoped from proofs.
- [Formalization](formalization/README.md): Lean developments and verification records.
- [References](references/README.md): external-source metadata and verification wrappers.

The [path manifest](notes/REPOSITORY_LAYOUT.json) records the old and new locations and original hashes. Git history preserves all integrated branch commits. The branch consolidation and directory migration did not run mathematical experiments.
