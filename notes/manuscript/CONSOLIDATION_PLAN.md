# Manuscript consolidation

**Alexander Kolpakov — Advent 2026**

The consolidation reduced ten editions to six. The new introductory paper [What does a residue remember?](../../manuscripts/tensors-and-torsors/README.md) brings the current catalogue to **seven editions**. Each has one `README.md`, standalone `main.tex` and `main.pdf`. The repository front page links to one reference and one catalogue.

| Previous edition | Current home |
| --- | --- |
| Integral metrics, tensor tags, and exact lattice readout | Reference backbone: the existing 47 working chapters and results summary. |
| Reference Theory for Exact Lattice Decoding | Reference chapter on exact decoding; shared gadget/ideal fragments occur once there. |
| Power Gadgets; Dyadic Cyclotomic Ideals | Decoding material in the reference and *Small Carries*. Unique announcement material is retained. |
| Values and Lines in Short Cyclotomic Lattice Balls | Reference chapter on short cyclotomic balls, including the scalar, line and certificate arguments. |
| Code Lattices Without Coordinates | Full proof chapter in the reference and a focused article. |
| Inside a Random Principal Ideal | Full proof chapter in the reference and a focused article, retaining the distributional hypotheses. |
| Reading a Cyclotomic Filter from Its Ideal | Full proof chapter in the reference and a focused article, retaining the tower promise. |
| Small Carries, Large Moduli | Focused account, generated from the same authoritative proof fragments as the reference. |
| What Can You Read from a Quantum Computation? | Separate introductory paper for a different audience. |

The [source and label crosswalk](CONSOLIDATION_MAP.json) records the actual imports. Labels and bibliography keys are namespaced inside the reference. The shorter articles link to their reference chapters. Shared text has one editable source; its appearance in a focused article does not create another source to maintain.

The [ten-title catalogue at fd21bd4](https://github.com/sashakolpakov/hooiwagen/tree/fd21bd4d8becc184331d0fffb01c8f15d99cb305/manuscripts) preserves the pre-merger publication files. For a revised shared fragment, the checker verifies its current bytes against the crosswalk and its original bytes against the path/hash map using the [archived packages](../../references/manuscript-editions/README.md).

The build checks all seven standalone files, TeX references and citations, output hashes, source preservation, archive hashes and local entry-point links. It performs no mathematical experiments. The merger changes presentation and navigation; it does not turn conditional or distributional results into unrestricted exact algorithms.
