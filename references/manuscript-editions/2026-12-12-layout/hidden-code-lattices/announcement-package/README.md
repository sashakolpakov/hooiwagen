# Code Lattices Without Coordinates

**Alexander Kolpakov — Advent 2026**

*Finding isometries and shortest vectors from Gram matrices*.

[Manuscript, 11 pages](manuscript.pdf) · [Technical announcement](../../../notes/working-papers/hidden-code-lattices/announcement-package/TECHNICAL_ANNOUNCEMENT.md) · [Accessible announcement](../../../notes/working-papers/hidden-code-lattices/announcement-package/ACCESSIBLE_ANNOUNCEMENT.md) · [LaTeX source](manuscript.tex) · [Bibliography for citation managers](references.bib)

## Original research objective

The original proposed title was *Quasi-polynomial quantum algorithms for integral lattices and module lattices of small rank over power-of-two cyclotomic rings*. This package presents the Construction A isometry and shortest-vector results developed during that investigation. Exact shortest-vector search for arbitrary invariant metrics on fixed-rank modules over dyadic cyclotomic rings remains open; the general objective is not claimed as a theorem of this manuscript.

## What the main theorem computes

Construction A lifts a linear code \(C\) to the integer vectors whose reductions modulo \(p\) belong to \(C\). The input consists of two rational Gram matrices presenting the same lift at a common positive rational squared scale. The sought certificate is an integer matrix \(U\) with determinant \(1\) or \(-1\) satisfying \(U^{\mathsf T}G_2U=G_1\). A reader can check this certificate without learning the original code or any planted choice of bases. [Theorem 1](manuscript.pdf#page=1)

For each fixed prime \(p\), coordinate length \(N\) and code dimension \(k\), sample one code uniformly from the \(k\)-subspaces of \(\mathbb F_p^N\). Both presentations come from that same code. The basis changes and common scale may depend on it. The uniform average bound uses a common limit \(S_{\max}\) on the number of bits in the two presentations. The zero-error quantum algorithm has expected quasipolynomial time, averaging over the code and the algorithm. The deterministic classical algorithm has \(2^{O(N)}\) average time over the code alone. Both bounds include a polynomial input-bit factor. They also hold for the two-Gram search with the prime omitted. [Classical bound and omitted-prime case, Corollaries 8–9](manuscript.pdf#page=6)

## Where to find the arguments

| Question | Pages | Result |
|---|---:|---|
| How can coordinates be recovered from a Gram matrix? | [3–5](manuscript.pdf#page=3) | Theorem 4 constructs a finite list of ambient lattices from the code hull. Lemma 5 indexes the candidates and Theorem 6 bounds their cost on average. |
| Why does a compatible pair of grids give an isometry? | [5–7](manuscript.pdf#page=5) | Lemma 7 tests signed code equivalence. A promised isometry transports a chosen source grid to some candidate target grid. The proof searches jointly for that target and a set of hull coordinates. |
| What can be recovered from a single Gram matrix? | [2–3](manuscript.pdf#page=2) | Corollary 2 gives all shortest vectors and independent witnesses for the successive minima. Its quasipolynomial average bound uses a supplied \(p\) with \(p^2=O(\log(2N))\). |
| What happens when the prime grows? | [7–9](manuscript.pdf#page=7) | Theorem 10 gives an explicit half-rate negacyclic family. Its consecutive evaluation checks restrict each minimizer to one coefficient block of fixed size. An infinite subfamily has normalized squared minimum at least \((2N)^{1/16}\). |
| What did the numerical checks measure? | [9–10](manuscript.pdf#page=9) | Exact arithmetic verifies small hidden presentations and larger coefficient-space examples. The references follow on pages 10–11. |

## Relation to earlier results

For a source with trivial hull, quantum quasipolynomial algorithms already compared its lattice against an arbitrary target. Ducas and Gibbons gave the lattice-hull construction, and the *Galactic* theorem includes the signed-projector comparison in the trivial-hull case. Biasse, Hostetler and Jaindungarwal treated nontrivial hulls in the random-code ensemble, achieving single-exponential Monte Carlo time with success probability tending to one. Their §7 asks for zero-error search with single-exponential average time. The present classical result answers that question, and the quantum result gives a quasipolynomial average over the same ensemble. Both present theorems assume the inputs are isometric. [Ducas–Gibbons](https://eprint.iacr.org/2023/194) · [*Galactic*, Corollary 42.6(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L533) · [Biasse–Hostetler–Jaindungarwal, Corollary 4 and §7](https://sacworkshop.org/SAC26/preproceedings/SAC2026_1-final42.pdf#page=20)

## Reading the numerical evidence

In the dimension-16 ternary isometry example, a basis change concealed a lattice with two compatible cubes at the original scale. The two codes recovered using the first target cube differed in whether an individual coordinate could avoid every word of weight five or six. The second target cube yielded a verified isometry. The check uses exact enumeration of unit vectors and a direct signed comparison of the resulting codes. [Two-Gram replay](../../../code/working-papers/hidden-code-lattices/announcement-package/experiments/hidden_hull_isometry.gp)

In the growing-prime example at \(N=32{,}768\), exact searches in dimension 16 determine the lower-dimensional minima. Theorem 10 lifts their complete shell, giving squared minimum \(1{,}666{,}332\) and \(65{,}536\) shortest vectors. For one mask the replay verifies a witness at all \(16{,}384\) original evaluation checks. The blind marked-Gram checks run in dimensions 16 and 32. These are classical computations. [Coefficient-space certificate](../../../code/working-papers/hidden-code-lattices/announcement-package/experiments/reversible_guarded_shell.gp) · [Hidden marked-Gram checks](../../../code/working-papers/hidden-code-lattices/announcement-package/experiments/reversible_hidden_chart.gp)

## Reproducing the package

Build from this directory with a TeX installation containing pdfLaTeX and latexmk. The source contains its full bibliography. The separate BibTeX file provides the same 15 citation keys for reuse.

~~~sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build manuscript.tex
~~~

With PARI/GP installed, run the four checks from this directory. Each uses the included exact ellipsoid routine and the data embedded in its script.

~~~sh
gp -q -f -s 256000000 experiments/hidden_hull_isometry.gp
gp -q -f -s 256000000 experiments/small_hull_cube.gp
gp -q -f -s 256000000 experiments/reversible_hidden_chart.gp
gp -q -f -s 256000000 experiments/reversible_guarded_shell.gp
~~~
