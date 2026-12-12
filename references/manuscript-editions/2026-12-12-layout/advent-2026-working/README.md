# Integral metrics, tensor tags, and exact lattice readout

**Alexander Kolpakov — Advent 2026**

[PDF](integral-metrics-and-exact-lattice-readout.pdf) · [Standalone TeX](integral-metrics-and-exact-lattice-readout.tex) · [Chapter notes](../../notes/advent-2026-working/README.md) · [Current theorem scope](../../notes/advent-2026-working/RESULTS_AND_REMAINING_GAP.md)

This working volume contains 47 chapters and the current results ledger. It separates unconditional unit/summand extraction, bounded-radius and approximation theorems from the unresolved unrestricted exact-SVP problem. Its 456-page typeset export is a reading copy of the source notes, not a new mathematical result or practical benchmark.

The [source manifest](source-manifest.json) pins all 48 included Markdown sources. The [build receipt](build-receipt.json) records the corresponding TeX/PDF hashes and typesetting checks.

Regenerate from the repository root with Pandoc, XeLaTeX, `latexmk`, and the fonts TeX Gyre Pagella (from TeX Live), STIX Two Math and Andale Mono:

```sh
python3 code/build/build_advent.py --source notes/advent-2026-working --output manuscripts/advent-2026-working
```

The generated TeX is standalone and may also be compiled with `latexmk -xelatex integral-metrics-and-exact-lattice-readout.tex`. No mathematical replay is invoked by the exporter.
