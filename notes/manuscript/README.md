# Manuscript editing and builds

**Alexander Kolpakov — Advent 2026**

The [seven current editions](../../manuscripts/README.md) each provide a standalone TeX file and PDF. The reference collects the theory; focused articles reuse the same authoritative proof fragments and cite the corresponding reference chapters.

- The two introductory papers have self-contained sources. See the [residue guide](guides/tensors-and-torsors.md) and the [quantum guide](guides/quantum-computation-intro.md). The [Sphinx site](../../docs/README.md) provides a shorter route through the residue example.
- [Working chapters](../advent-2026-working/README.md) and [TeX sources](src/) own the text. The build generates the publication files. When a formerly published source is revised, the historical package preserves its original bytes.
- Each research article's worked example lives in its editorial source directory in a file named `standalone-reader.tex`. The [build catalogue](../../code/build/manuscripts.json) places that material in the focused edition and records its checksum. In the Code Lattices source, paragraphs between the two collected-edition supplement markers appear in the reference volume, where the supporting results are developed.
- [Consolidation map](CONSOLIDATION_MAP.json) records imported sources, destinations and labels. The [consolidation record](CONSOLIDATION_PLAN.md) explains the retired titles.
- [Implementation guides](guides/) describe the code. [Historical editions](../../references/manuscript-editions/README.md) retain old PDFs and packages.
- [Current build record](build/current.json) contains source and output hashes. The original [publication path map](PUBLICATION_LAYOUT.json) remains unchanged.

```sh
python3 code/build_manuscripts.py --check
python3 code/build_manuscripts.py --title tensors-and-torsors --build
python3 code/build_manuscripts.py --title reference --build
python3 code/check_repository.py
```

Builds require Python with `pypdf` and `fonttools`, Pandoc, and a TeX installation providing `latexmk`, pdfLaTeX and XeLaTeX. Every publication compiles in an isolated directory. These commands typeset documents and check their references; they do not run mathematical experiments.

A reference `--check` compares the generated consolidation map with the published copy. After editing the reference, run `--title reference --build` to publish the updated map, TeX, PDF and build record together once all selected titles pass.

`--verify-baseline` compares visible text with the pre-consolidation editions. Use it with an explicit title that has a historical PDF. The first edition of *What does a residue remember?* has no earlier PDF. Its build records that comparison as `null`. The merged reference and articles with new reference links intentionally differ; source preservation is checked separately by the crosswalk and archive hashes.
