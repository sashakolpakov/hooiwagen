# Manuscripts

**Alexander Kolpakov — Advent 2026**

The [six-title consolidation proposal](../notes/manuscript/CONSOLIDATION_PLAN.md) gives the proposed folders, proof dependencies and preservation checks. It is a plan; the current editions below remain in place.

The [repository catalogue](../README.md) links each current PDF and its TeX source. The [Advent working manuscript](advent-2026-working/integral-metrics-and-exact-lattice-readout.pdf) is the current all-input research account; its editable chapter notes are in [notes/advent-2026-working](../notes/advent-2026-working/README.md). The [results ledger](../notes/advent-2026-working/RESULTS_AND_REMAINING_GAP.md) separates the proved unconditional statements from the unrestricted exact-search gap.

The two short gadget/ideal papers are announcements. [Small Carries, Large Moduli](exact-decoding.pdf) and [Reference Theory](dyadic-decoding/dyadic-companion.pdf) carry their proofs and extensions. The [detailed guide](../notes/manuscript/GUIDE.md) maps those theorems to sources. Other papers retain their own distributional, structural or bounded-radius assumptions; they do not claim an arbitrary-input exact optimizer.

From the repository root:

```sh
python3 code/manuscript/package.py --check
python3 code/manuscript/package.py --build
```

These commands typeset the four gadget/ideal articles and rebuild their source bundles; they do not run the mathematical replay programs. They require `latexmk`, pdfLaTeX and Python with `pypdf`. Use [code/build_manuscripts.py](../code/build_manuscripts.py) for an individual additional TeX driver. The Advent export has its own documented builder alongside its generated source manifest.

[release-manifest.json](release-manifest.json) records the packaged articles' hashes. Source ZIPs are self-contained release artifacts, with their internal paths and build instructions. The [5 December review editions](review-2026-12-05/) remain immutable historical artifacts; their original bylines and contents are preserved as evidence.
