# Manuscript assessment, 5 December 2026

## Judgment and version boundary

The work supports a **strong specialist paper in lattice algorithms and computational number theory**. It contains a genuine resolution of a recent gadget-decoding question, a sharp sparse-generator CVP boundary, and a substantive classical exact-SVP theorem for a natural class of cyclotomic principal ideals. It does not establish general quasipolynomial exact SVP or a practical break of a post-quantum cryptosystem. Calling it merely a collection of minor improvements would also understate what is proved.

The manuscripts changed during this review. Detailed inspection first covered the 23-page submission and 77-page reference, then the new 26-page submission and its matching standalone source. At final inventory the live submission had become **27 pages** and the reference **86 pages**. The later versions add a stronger trinomial proof and hidden-metric results. Those later additions are not all independently checked in this assessment. The novelty and proof-detail conclusions below refer to the preserved **26/77-page snapshots** unless expressly stated otherwise.

The [reviewed submission](../references/manuscript-editions/2026-12-12-layout/review-2026-12-05/exact-decoding-26pp.pdf), [reviewed reference](../references/manuscript-editions/2026-12-12-layout/review-2026-12-05/reference-77pp.pdf), [matching standalone source](../references/manuscript-editions/2026-12-12-layout/review-2026-12-05/exact-decoding-26pp-source.zip), [hashes](../references/manuscript-editions/2026-12-12-layout/review-2026-12-05/snapshot.json), and [build/dependency audit](manuscript/review-2026-12-05/package-audit.md) are preserved. No manuscript text was edited by this review.

## Length, completeness and level of detail

| Document | Live length at final inventory | Closely reviewed version | Assessment |
|---|---:|---:|---|
| Small Carries, Large Moduli | 27 pages | 26 pages, references start on p. 25, 28 bibliography entries | Substantial and dense submission. Its principal proofs are included. |
| Reference Theory for Exact Lattice Decoding | 86 pages | 77 pages, references start on p. 74, 54 bibliography entries | A research reference volume, with much wider scope and some supplementary proof dependencies. |
| Focused ideal paper | 8 pages | 8 pages, references start on p. 7 | Historical focused presentation, easier entry point for the ideal decoder. |
| Focused gadget paper | 5 pages | 5 pages, references start on p. 5 | Historical focused presentation of the scalar and tensor algorithms. |

The reviewed submission contains approximately 10,900 running-prose words, excluding mathematics, and the reviewed reference about 32,100. Bibliographies begin on pages shared with body text. These are not short announcements.

The submission is self-contained in the usual mathematical sense. It derives the finite carry lists, layer bounds, transitions, reconstruction and arithmetic costs. It proves the hardness reductions and localizes their integer optimizers. It constructs the ideal cut groups from the basis and proves the width estimate. The trinomial section includes the nonzero filter argument, small-field fallback and coefficient-height analysis. Named external tools include exact low-dimensional lattice algorithms, reverse Minkowski, Baker–Wüstholz, and the NP-complete grid problem. Reproving those established results is unnecessary for an ordinary research article.

The reference is less strictly self-contained as a PDF. Its reduction from general invariant inputs invokes `COEFFICIENT_REDUCTION.md` and `DYADIC_GRAPH_LIFT.md`, which are included in the research archive. Its quantum comparison uses additional supplied notes. The fixed-rank recognition theorem invokes an external module-isometry result through a pinned Lean statement; a human-readable theorem citation would be easier to check. Some degree-32 conclusions use exact executable certificates. The rational 1.23 certificate is especially well documented, with the arithmetic needed to reconstruct it printed in the paper.

The detail is appropriate for a lattice-algorithms specialist. The proofs are more than sketches. The scalar carry proof and dominant-generator argument are particularly lucid. The main presentation nevertheless has several substantial stories competing for attention: gadgets, sparse CVP hardness, sparse SVP, ideal widths, and random graph shells. The reference has thirty main sections plus appendices in the reviewed version; it is best treated as a reference, with a theorem/dependency map and a prescribed reading path, rather than as a single linear narrative.

All four older focused/combined builds and the reviewed 26-page standalone build succeeded cleanly. The 26-page source reproduces the PDF text on every page, with resolved references. During the review the modular TeX had already moved beyond that PDF while the research archive still held the 23-page paper. The author subsequently published successors. Future releases should distribute a consistently versioned PDF, standalone source and research archive.

## Novelty and estimated impact by result

### Exact SVP for trinomial-generated dyadic ideals

The reviewed Theorem 6.1 proves deterministic classical exact SVP in
\[
n^{O((\log(2H)\log(2n))^6)}\operatorname{poly}(\beta)
\]
for a supplied three-term generator of primitive coefficient height \(H\). Every placement is allowed, and no spectral promise is imposed. Thus coefficients with polylogarithmic bit length give a quasipolynomial guarantee. The reviewed proof's Chebyshev filter, low-degree fallback and quadratic logarithm estimate were independently inspected without finding a material gap.

The meaningful improvement is growing height. For fixed \(H\), elementary enumeration through squared norm \(3H^2\) is already polynomial; it is already quasipolynomial for polylogarithmic \(H\). The new result reaches \(H=n^c\) and \(H=\exp((\log n)^c)\), including cancellation between large comparable coefficients. An additional placement result covers arbitrary heights outside at most one simultaneous Galois orbit for each fixed triple of magnitudes. That is a statement about placements, not a distribution over cryptographic keys.

I found no earlier exact result with this scope. Existing general principal-ideal work gives approximate SVP from a generator, so it does not subsume the theorem. Novelty confidence is moderate rather than an exhaustive priority claim. [Cramer–Ducas–Peikert–Regev, Section 6](https://web.eecs.umich.edu/~cpeikert/pubs/logunit.pdf#page=15)

There is an elementary strengthening of the input formulation. Under the same bounded-height promise, an ordinary ideal basis in standard power-basis coordinates suffices. Its rational coordinate content equals the content of a principal generator. Normalize that content, enumerate at most \(O(n^3H^3)\) integral trinomials, and test equality of generated ideals by HNF. For the stated height range this is quasipolynomial and fits inside the reviewed bound. This is a corollary of the theorem, not recognition of arbitrary hidden metrics. It prevents advertising a needlessly weak supplied-generator restriction in this particular regime.

**Impact:** a substantive exact-complexity result, and the closest current contribution to the original research objective. It is an attractive specialist headline. It remains a restricted principal-ideal family rather than general ideal SVP.

### Dominant-coefficient generators

The polynomial whole-shell algorithm allows arbitrary support and coefficient height when one coefficient is at least the sum of the magnitudes of the others. Its short averaging proof reduces every minimum to an integral output of squared norm at most eight after two elementary filters.

A fixed positive relative dominance margin already bounds the multiplier norm by a constant and permits elementary polynomial enumeration. The new scope is vanishing margins and exact equality, with one uniform polynomial bound and recovery of the entire shell. The generator itself need not be shortest.

**Impact:** an elegant conceptual result with a clean proof. The displayed exhaustive algorithm is theoretical: the norm-eight ball alone has more than \(10^{17}\) signed unit-support vectors at dimension 256. The reviewed release includes no implementation of this general algorithm.

### Two coefficients versus three for exact CVP

The sharp statement is polynomial-time CVP for every supplied one- or two-term generator, versus NP-completeness for the fixed-coefficient family \(9+X+X^{\sqrt n+1}\). Its completely split index and bounded rational targets further specify the hard family.

Principal cyclotomic ideal CVP was already NP-complete, including on fixed families. Moreover, easy SVP and a well-conditioned multiplication basis already follow from the dominant-generator construction in that prior work. Those features alone should not be presented as new. The contribution is the sharp coefficient-count threshold with three fixed small coefficients. [Liu–Feng–Pan, Theorem 3.5 and Section 4](https://arxiv.org/html/2608.23828v2)

A close missing comparison in the reviewed release is Ordentlich–Roth's NP-completeness of Euclidean binary detection for a fixed three-tap two-dimensional convolution. The new proof transfers this kind of geometry into an unrestricted integer negacyclic ideal, with control of wraparound and, in the digit version, modular carries. That transfer is substantive. It is not the first discovery that three-tap convolution can be hard. [Ordentlich–Roth, Theorem 1.3](https://ronny.cswp.cs.technion.ac.il/wp-content/uploads/sites/54/2016/05/isi.pdf#page=2)

**Impact:** a memorable structural complexity theorem. Combined with the positive trinomial SVP result, it gives a particularly clear account of how exact SVP and exact CVP differ on the same algebraic family. Three digits suffice in the coupled-string theorem; the sharp two-versus-three boundary was proved for principal generators.

### Arbitrary-modulus power gadgets and tensor factors

The scalar decoder answers the polynomial-time part of Micciancio's stated arbitrary-modulus parity-check gadget question, at fixed base and standard digit length. It gives arbitrary rational targets, all residues and exact tie counts. The nonorthogonal tensor result is separately parameterized by the supplied factor's rank. This is genuine novelty relative to the identified source. The question is in Section 8, p. 27 of the identifiable November version, not Section 7 as cited in the reviewed release. [Micciancio, open questions](https://eprint.iacr.asia/2026/2833.pdf#page=27)

**Impact:** the clearest resolution of a named open question, on a widely used lattice type. It is the best candidate for practical implementation work. The algorithm does not establish a general linear-time decoder, and the earlier linear algorithm remains better at the special modulus \(q=b^n\).

### Exact decoding beyond common subfield descent

Pan and collaborators already accept a basis and explicitly cover CVP. The new contribution is combining different local requirements, signed exceptional factors and arbitrary ramification while charging rational prime sizes, even when the whole ideal no longer descends. The paper gives an infinite family with trivial stabilizer and no similarity to an ideal extended from a proper subfield, yet polynomial decoding. This is a genuine expansion of the guaranteed class. [Pan–Xu–Wadleigh–Cheng, Theorem 6 and Remark 6](https://arxiv.org/pdf/2004.10278#page=17)

Stabilizer-based algorithms also deserve comparison in the main text. Their existence does not eliminate the new separation. Sampling by absolute ideal norm remains different from sampling rational primes, as the manuscript correctly explains. [Boudgoust–Gachon–Pellet-Mary](https://eprint.iacr.org/2022/709.pdf) · [Felderhoff–Pellet-Mary–Stehlé–Wesolowski](https://eprint.iacr.org/2023/1370)

**Impact:** substantial specialist algorithmic progress with explicit recognizable families. It leaves the difficult large completely split prime instances outside its quasipolynomial guarantee.

### Complete shells of uniform negacyclic graphs

The full \(4n\)-vector shell below \(Q\le(1-\epsilon)n/(\pi e)\), including uniform nonunits, is sharper than the related regularity and minimum lower bounds identified in the literature. The proof combines the established ideal-divisor counting method with reverse Minkowski and a denominator estimate. It has a factor-two gap to the universal upper obstruction. [LPR, Theorem 7.4](https://web.eecs.umich.edu/~cpeikert/pubs/toolkit.pdf#page=36) · [Pellet-Mary–Stehlé, Lemma B.1](https://eprint.iacr.org/2021/821.pdf) · [Regev–Stephens-Davidowitz](https://annals.math.princeton.edu/2024/199-1/p01)

**Impact:** useful theoretical information about a specific ensemble. It does not establish a result for planted-key distributions or a cryptographic attack.

## Practical evidence and priorities

The gadget implementation has strong finite validation: 135 SVPs and 3,240 affine CVPs against an independent method, including ties. The 256- and 512-coordinate examples show moderate state counts but independently verify feasibility and objective values, not exhaustive optimality. Ideal examples check exact small cases and structured large cases; a sparse independent method was faster on one mixed-prime target. These are useful checks, with no demonstrated general performance advantage. The new general trinomial and dominant-generator SVP algorithms have no implementation or timing evidence in the reviewed release.

For presentation, I would lead with a small number of precise claims, especially the exact-SVP/CVP boundary for sparse principal ideals and the arbitrary-modulus gadget question. The reference can carry broader extensions. For implementation, the scalar gadget is ready for meaningful comparative timing. For the new SVP theorem, near-cancellation cases with growing heights are the informative benchmark; small ternary coefficients would mostly exercise an already elementary regime.

Before circulation, synchronize release artifacts, correct the closest literature comparisons, and make the broad open-problem statement explicitly about **power-of-two conductors**. Rank-two exact canonical SVP hardness is known over odd prime conductors. [Liu–Feng–Pan, November 2026 version](https://arxiv.org/abs/2609.01469v2)

The overall assessment is stronger than “just useful,” but below a field-wide bombshell. There are credible, publishable structural advances and a natural exact-SVP class with a clean quasipolynomial theorem. A general worst-case solution or demonstrated impact on deployed post-quantum security would be a different level of result.
