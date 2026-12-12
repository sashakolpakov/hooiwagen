# Manuscripts

**Alexander Kolpakov — Advent 2026**

The two short papers are **research announcements**. The longer paper and reference volume carry the proofs and theory.

| Document | Role |
| --- | --- |
| [Power gadgets](power-gadget/power-gadget.pdf) | Announcement: arbitrary-modulus decoding and tensor extension |
| [Dyadic cyclotomic ideals](dyadic-decoding/dyadic-decoding.pdf) | Announcement: exact ideal decoding and its scope |
| [Small Carries, Large Moduli](exact-decoding.pdf) | Full paper: main algorithms, proofs and hardness boundaries |
| [Reference Theory for Exact Lattice Decoding](dyadic-decoding/dyadic-companion.pdf) | Reference volume: extended proofs, hidden metrics, module and code theory, reductions and limits |

Use the [manuscript guide](GUIDE.md) for reading order, theorem-to-proof mapping, reproducibility, and the distinction between proved results and experiments. The [release manifest](release-manifest.json) records PDF page counts and hashes.

The [standalone full-paper source](hexagon-source.zip) contains a single `main.tex`. The [research bundle](dyadic-decoding/dyadic-decoding.zip) contains editable sources and replay programs; the [gadget bundle](power-gadget/power-gadget.zip) focuses on the gadget material. Rebuild from the repository root with `python3 manuscript/package.py --build`.

The [5 December development record](RESEARCH_CHANGES_2026_12_05.md) and [immutable earlier review](review-2026-12-05/) preserve previous editions and assessments. They are historical records, not substitutes for the current PDFs.
