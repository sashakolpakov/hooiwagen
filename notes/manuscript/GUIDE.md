# Manuscript guide

**Alexander Kolpakov — Advent 2026**

The two short papers are research announcements: results, motivation, proof ideas and pointers. **Small Carries, Large Moduli** gives the main proofs. **Reference Theory for Exact Lattice Decoding** develops the broader theory and additional results. The announcements do not replace those proofs.

## Reading order

| Document | Role | Source |
| --- | --- | --- |
| [Power gadgets](../../manuscripts/power-gadget/power-gadget.pdf) | Announcement: arbitrary-modulus decoding and tensor extension | [Driver](../../manuscripts/power-gadget/power-gadget.tex) |
| [Dyadic cyclotomic ideals](../../manuscripts/dyadic-decoding/dyadic-decoding.pdf) | Announcement: ideal-basis decoder and arithmetic bounds | [Driver](../../manuscripts/dyadic-decoding/dyadic-decoding.tex) |
| [Small Carries, Large Moduli](../../manuscripts/exact-decoding.pdf) | Full paper: central algorithms, proofs and hardness boundaries | [Driver](../../manuscripts/exact-decoding.tex) |
| [Reference Theory](../../manuscripts/dyadic-decoding/dyadic-companion.pdf) | Extended proofs, modules, hidden metrics, reductions and obstructions | [Driver](../../manuscripts/dyadic-decoding/dyadic-companion.tex) |

Start with the relevant announcement, then its full-paper sections. Use the reference for extensions and limits. The [release manifest](../../manuscripts/release-manifest.json) records exact page counts and SHA-256 hashes.

The full paper includes its local arguments and states the external results it invokes. The reference includes the main-family proofs and extensions; some general reductions also cite root-level research notes and established lattice algorithms. Neither document reproves every cited theorem. The announcements intentionally omit technical proofs.

## Proof map

Each theorem states its norm, input model, running time and dependencies. Here n denotes degree or digit length, and beta denotes written input length.

| Result and scope | Proof sources |
| --- | --- |
| Every modulus, arbitrary-target power-gadget CVP: O(b n^(3/2)) arithmetic at standard digit length; polynomial bits for fixed base b | [Scalar proof](../../manuscripts/power-gadget/scalar.tex), in full paper and reference |
| Supplied rank-m tensor factor, specified product metric: exact CVP/SVP in (nb)^O(m) poly(beta) | [Tensor proof](../../manuscripts/power-gadget/tensor.tex), in full paper and reference |
| Ordinary ideal basis: exact CVP/SVP controlled by measured block width and subfield degree; arbitrary dyadic exponent | [Block profile](../../manuscripts/dyadic-decoding/block-profile.tex), [trellises](../../manuscripts/dyadic-decoding/basis-trellis.tex), [ramification](../../manuscripts/dyadic-decoding/ramified.tex) |
| Unconditional quasipolynomial families: an arbitrary ideal descended from degree O(log^2 n), any signed dyadic power, and O(log n) signed prime factors over polynomial-size rational primes | [Introduction](../../manuscripts/dyadic-decoding/ideal-introduction.tex), [width bound](../../manuscripts/dyadic-decoding/block-profile.tex), in full paper and reference |
| Trinomial generators of quasipolynomial primitive height: deterministic quasipolynomial exact SVP at every placement | [Trinomial theorem](../../manuscripts/dyadic-decoding/trinomial-svp.tex), in full paper and reference |
| Fixed coefficient magnitudes, arbitrary height: quasipolynomial exact SVP outside at most one Galois orbit of placements | [Placement theorem](../../manuscripts/dyadic-decoding/trinomial-placements.tex), in full paper and reference |
| A coefficient at least the sum of the other magnitudes, including equality: polynomial recovery of the complete shortest shell at arbitrary support and height | [Dominance theorem](../../manuscripts/dyadic-decoding/dominant-svp.tex), in full paper and reference |
| Supplied principal generators: two coefficients permit polynomial CVP; a fixed three-coefficient family gives NP-completeness despite known shortest vectors | [Two versus three shifts](../../manuscripts/dyadic-decoding/three-shifts.tex), in full paper and reference |
| Coupled digit strings: exact CVP hardness at the specified fixed moduli; three nonzero multiplier digits suffice in a further family | [Two strings](../../manuscripts/power-gadget/two-strings.tex), [sparse multiplier](../../manuscripts/power-gadget/sparse-multiplier.tex), in full paper and reference |
| Uniform full-ring graph multiplier: complete shortest shell below the stated linear modulus threshold; linear-time binary SVP for every multiplier | [Uniform graph](../../manuscripts/dyadic-decoding/uniform-graph.tex), [binary rule](../../manuscripts/dyadic-decoding/uniform-binary.tex), in full paper and reference |
| Hidden rank-one coefficient basis: expected zero-error quantum quasipolynomial recognition under the stated condition bound, plus an outlier extension | [Hidden-window theorem](../../manuscripts/dyadic-decoding/hidden-window.tex), in reference |
| General fixed-rank SVP reductions to coupled digits and, for bounded numerical minima, even unimodular dyadic lattices | [Digit graph](../../manuscripts/dyadic-decoding/digit-graph.tex), [unimodular lift](../../manuscripts/dyadic-decoding/unimodular-general.tex), [numerical bound](../../manuscripts/dyadic-decoding/unimodular-cap.tex), in reference |

The reference also develops [self-dual codes](../../manuscripts/dyadic-decoding/selfdual.tex), [small-denominator shells](../../manuscripts/dyadic-decoding/shells.tex), [rectangular uniform modules](../../manuscripts/dyadic-decoding/uniform-module-checks.tex), and [projection obstructions](../../manuscripts/dyadic-decoding/projection-enumeration.tex). Its table of contents is the detailed theory index.

## Scope and open questions

The sparse-generator theorems use the displayed coefficient presentation. The ideal decoder takes a fractional ideal basis in power-basis coordinates and measures the width it will pay for; a large split-prime ideal can still have exponential cost. Hidden-metric recognition has its own promises. Uniform graph sampling differs from the special graphs produced by reductions from native prime ideals. Quasipolynomial complexity alone does not establish practical performance.

General worst-case exact SVP for fixed-rank modules over power-of-two cyclotomic rings, including nonfree modules and arbitrary invariant metrics, remains open. A bounded-cost, input-generated collection of lower-field subproblems retaining a minimum is a central missing step. The [acquisition handoff](../ACQUISITION_RESEARCH_HANDOFF.md), [frozen experiment](../LOWER_FIELD_ACQUISITION_EXPERIMENT.md), and [held-out follow-up](../RAMIFIED_FLAG_HOLDOUT_EXPERIMENT.md) distinguish successes from certified failures. The structured-family and ensemble results alone do not establish a security result for a deployed cryptosystem.

## Reproduce the computations

Run from the repository root. These are classical exact-arithmetic checks, independent small-instance comparisons, or measurements; they do not simulate quantum computation or replace asymptotic proofs.

```sh
python3 code/run.py manuscript/power-gadget/verify.py
python3 code/run.py manuscript/power-gadget/tensor_check.py
python3 code/run.py manuscript/dyadic-decoding/block_decode.py
python3 code/run.py manuscript/dyadic-decoding/block_profile.py
python3 code/run.py experiments/digit_matching.py
python3 code/run.py experiments/digit_filtration.py
python3 code/run.py experiments/uniform_ring_graph.py
python3 code/run.py experiments/uniform_module_check.py
python3 code/run.py experiments/generator_filter_svp.py
python3 code/run.py experiments/hidden_window.py
python3 code/run.py experiments/frozen_metric_windows.py
python3 code/run.py experiments/three_term_ideal_cvp.py --all-spheres
python3 code/run.py experiments/sparse_grid_coupling.py
python3 code/run.py experiments/unimodular_native_lift.py
python3 code/run.py experiments/unimodular_hyperbolic.py
python3 code/run.py experiments/native_modular_orbit.py
python3 code/run.py experiments/filtered_row_shell.py
```

The scalar and tensor checks use standard Python; ideal block programs use SymPy. Further checks may need SymPy, python-flint, or PARI/GP. The [gadget implementation guide](../../manuscripts/power-gadget/README.md) and [ideal implementation guide](../../manuscripts/dyadic-decoding/README.md) describe APIs, dependencies, measurements and further commands. General sparse-generator algorithms have theoretical bounds, not yet a demonstrated practical speedup at large dimension.

## Build and package

Shared TeX sections carry the mathematics. Changing an announcement does not alter the full-paper proofs. Builds require `latexmk`, `pdflatex`, packages named in the drivers, and Python with `pypdf`.

```sh
# Temporary validation only
python3 code/manuscript/package.py --check

# Rebuild and publish all four PDFs and release archives locally
python3 code/manuscript/package.py --build
```

The [standalone source ZIP](../../manuscripts/hexagon-source.zip) contains the full paper flattened to `main.tex`: extract into an empty directory and run `latexmk -pdf -halt-on-error main.tex`. The [research ZIP](../../manuscripts/dyadic-decoding/dyadic-decoding.zip) contains modular sources, PDFs and executable checks; the [gadget ZIP](../../manuscripts/power-gadget/power-gadget.zip) contains focused material and proof sources. The packager rebuilds from repository files, validates the standalone paper against the modular one, and records hashes in [release-manifest.json](../../manuscripts/release-manifest.json).

## Earlier editions and research record

The [26-page full-paper and 77-page reference snapshots](review-2026-12-05/) are immutable review artifacts. Their [review](../MANUSCRIPT_REVIEW_2026_12_05.md) evaluates that edition, not later additions. The [development record](RESEARCH_CHANGES_2026_12_05.md) preserves the previous manuscript index's updates.

For work outside the papers, use the [repository audit](../REPOSITORY_AUDIT.md), [result index](../REPOSITORY_RESULT_INDEX.md), and [research overview](../RESEARCH_OVERVIEW.md). Those notes include conditional algorithms, failed approaches and examples as well as theorems; inclusion is not a claim that every proposed route is complete.
