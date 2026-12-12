# Manuscript consolidation plan

**Alexander Kolpakov — Advent 2026**

**Status: editorial consolidation proposed; publication-folder cleanup implemented.** The [current ten-title catalogue](../../manuscripts/README.md) now has one folder per title, each containing only a README, standalone TeX and PDF. Shared editorial sources, build records and historical packages are outside `manuscripts/`. The six-title proof merger below has not retired or replaced any current title.

**Target: six current manuscripts, six standalone TeX files, six PDFs.** Use one volume for the repository's published theory and five papers for readers who need a particular problem, algorithm, or introduction. Each paper has its own folder. The source inventory below is for [the pre-consolidation edition](https://github.com/sashakolpakov/hooiwagen/tree/d4bea13bd56885030e5fe228c89a1f583159cade/manuscripts).

## Proposed manuscripts README

| Folder under `manuscripts/` | Manuscript and audience | Dependency in the body |
| --- | --- | --- |
| `reference/` | **Integral metrics, tensor tags, and exact lattice readout**. Start here for theorem statements, hypotheses, proofs, algorithms and open problems across the collection. | Owns all repository-authored proofs used by the collection. Cite external results at their published sources. |
| `small-carries/` | **Small Carries, Large Moduli**. For readers implementing gadget and ideal decoders or comparing their hardness boundaries. | Cite the reference chapters on carries, ideal-basis width and hardness at each statement or algorithm that uses them. |
| `code-lattices/` | **Code Lattices Without Coordinates**. For readers recovering structure from Gram matrices. | Cite the reference's Construction A, code-hull and isometry results. Keep the distinction between two-Gram isometry and one-Gram shortest-vector results. |
| `random-principal-ideals/` | **Inside a Random Principal Ideal**. For readers interested in distributional shortest-shell recovery. | Cite the reference's acquisition, probability and shell-recovery results. Retain the generator distribution and success quantifiers in the paper. |
| `cyclotomic-filters/` | **Reading a Cyclotomic Filter from Its Ideal**. For readers reconstructing promised tower structure from an ideal. | Cite the reference's filter reconstruction and boundary-tie theorems. State the input promise in the paper. |
| `quantum-readout/` | **What Can You Read from a Quantum Computation?** A standalone introduction. | Link the lattice examples to the reference where they occur. Elementary explanations and worked examples remain readable independently. |

The live README should pair each title with direct PDF and TeX links, give a one-sentence reading order, and identify the reference chapter used by each paper. A paper should name and cite the reference result in its own text at the point of use. Stable section and theorem labels, with printed descriptions, survive repagination. Use edition-pinned links in released PDFs. The reference should be readable without consulting any of the five shorter papers for a repository-authored proof.

Each folder exposes one title-matched `.tex` and one `.pdf`. Keep the dependency README at the top. Modular editorial sources, build manifests and packaging scripts can stay under `notes/` and `code/`; the build should produce a standalone TeX file for each publication. Give an editable source one owner, and generate the standalone copy where needed.

## How the current editions map into the six

- Use the **47-chapter Advent volume** as the reference backbone. It covers ordinary integral lattices and marked modules under different hypotheses. Preserve the distinction between exact fixed-radius search, all-input approximation, and the open unrestricted exact problem.
- Absorb the **91-page Reference Theory for Exact Lattice Decoding**. It contributes arbitrary-modulus gadget decoding, ideal and module algorithms, hidden metrics, and hardness boundaries. Merge these at the level of statements and proofs. The 27-page **Small Carries** paper and that volume share 17 TeX fragments. Keep one proof of each shared result, and capture the two main-paper-only fragments, including the ideal introduction and references.
- Fold the two short **Power Gadgets** and **Dyadic Cyclotomic Ideals** announcements into the opening and examples of *Small Carries*. Preserve any unique statement, example, distributional qualifier or citation. Retire their standalone current PDFs once this is checked.
- Absorb **Values and Lines in Short Cyclotomic Lattice Balls** in a named part of the reference. Preserve the explicit radius, Laguerre stability estimate, Hermitian-value and half-field-line algorithms, and the certificate. The later general ball theorem alone does not contain this proof.
- Give the **code-lattice**, **random-ideal** and **filter** results full homes in the reference, including prerequisites and costs. Keep these three existing specialist titles as focused accounts. For the code-lattice paper, the announcement-package PDF has identical extracted page text to the main copy. Preserve the package's bibliography, announcements and archival bytes separately.
- Retain the **quantum primer** for its different readership. Keep classical replays, source data and build receipts linked to the results they check. Preserve the two **5 December review editions** and their hashes as historical editions.

## Migration and acceptance checks

1. Freeze the current catalogue. It has ten current titles across 106 tracked files, including 75 TeX files, 13 PDFs and six ZIPs. Inventory all source fragments, driver-body text, conditional-macro variants and ZIP members, preserve unique material, and list the immutable former locations of retired editions. Keep distinct archive bytes even when the reader-facing text is equivalent.
2. Build the reference first. Record a crosswalk from each existing theorem, proof, algorithm, example and bibliography entry to its new stable destination. Label genuine duplicate proofs and preserve distinct proofs of the same theorem. Reconcile theorem hypotheses and stated error, determinant, input-height and runtime conventions. Working conjectures and open questions retain their status.
3. Edit the five shorter papers against the crosswalk. Put a chapter/theorem citation in each paper's body and retain enough of the local statement for a reader to know when it applies. Verify that references point one way for proofs. Move code, replays and historical packages to their designated repository or release locations before retiring any live title.
4. Update the builders and both catalogue READMEs together. The current four-paper packager uses cross-folder TeX inclusions, hardcoded archive targets and PDFs with relative links. The Advent exporter currently assumes 47 chapter notes. Build the new reference from an explicit source order; compile every published standalone TeX file from a clean directory with the stated engine. Regenerate the current build manifest. Preserve the historical path map in `notes/REPOSITORY_LAYOUT.json` byte for byte. Record this migration in a second map and update the live link checker to follow both maps.
5. Check six folders, six standalone TeX files and six current PDFs. Every current manuscript must carry **Alexander Kolpakov — Advent 2026**. Check bibliography entries, theorem destinations and links in the rendered PDFs as well as in Markdown. Compare migrated content against the proof crosswalk and check the original archive hashes. Switch the catalogue only when the reference covers every retained paper and historical editions remain retrievable.

The baseline is ten current titles rather than thirteen: two of the thirteen PDFs are review editions and one is the second distribution of the code-lattice paper. The six-title count preserves distinct audiences while giving proofs one home.
