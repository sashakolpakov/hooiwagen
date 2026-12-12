# Manuscript editing and builds

**Alexander Kolpakov — Advent 2026**

The [publication catalogue](../../manuscripts/README.md) contains only reader-facing downloads. Each title has a README, one standalone TeX file and one PDF.

- [TeX editorial sources](src/): one authoritative copy of each shared fragment. The gadget and ideal papers share these files; their publication TeX is generated.
- [Working reference chapters](../advent-2026-working/README.md): authoritative Markdown for the 47-chapter volume.
- [Detailed guides](guides/): APIs, reproduction instructions and editorial context formerly mixed with publications.
- [Historical editions and source packages](../../references/manuscript-editions/README.md): preserved PDFs, ZIPs, duplicate release packages and old build receipts.
- [Publication path map](PUBLICATION_LAYOUT.json): every file from the previous manuscript tree, its preserved destination and original SHA-256.
- [Six-title editorial consolidation plan](CONSOLIDATION_PLAN.md): the separate proof-merging plan. The folder cleanup preserves all ten existing titles.

```sh
python3 code/build_manuscripts.py --check
python3 code/build_manuscripts.py --title small-carries --build
python3 code/check_repository.py
```

Builds require Python with `pypdf` and `fonttools`, Pandoc, and a TeX installation providing `latexmk`, pdfLaTeX and XeLaTeX. They use temporary directories, typeset documents and check references; they do not run mathematical experiments. Current build hashes are recorded in `build/current.json`. Add `--verify-baseline` to require agreement with the preserved pre-cleanup PDFs: exact page text, or the identical complete symbol sequence after removing only verified page-number footers and whitespace when pagination changes.
