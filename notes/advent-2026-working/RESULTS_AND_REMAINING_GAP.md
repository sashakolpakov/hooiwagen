# Established results and the remaining exact-search problem

**Alexander Kolpakov — Advent 2026**

This summary distinguishes the unconditional theorems in the working manuscript from the still-open goal of unrestricted, practical quasipolynomial exact shortest-vector recovery. Here \(n\) is the power-of-two field degree, \(r\) the native module rank, and \(\beta\) the original binary input length. The module results concern marked lattices over power-of-two cyclotomic rings, with rational invariant metrics; their algorithms are bounded-error quantum algorithms.

## What is established

| Input and task | Guarantee | Scope and cost |
| --- | --- | --- |
| Ordinary positive integral Gram matrix | Complete unit-vector and indecomposable unimodular-summand recovery, with declared confidence | Unconditional quasipolynomial quantum algorithm; this is not arbitrary shortest-vector recovery. [Theorem A](INTRODUCTION.md#unconditional-results-and-the-separate-coverage-premise) |
| Every fixed-rank cyclotomic module, arbitrary rational invariant metric and rational target | Complete closed affine ball at squared radius \(C s_1\), including every boundary tie | For every fixed \(r,C\), time \(2^{O_{r,C}(\log^2(2n))}\operatorname{poly}_r(\beta)\). The least canonical squared slope is \(s_1\). No favorable ideal class, free basis, or supplied shortest word is assumed. [Theorem C](INTRODUCTION.md#unconditional-results-and-the-separate-coverage-premise) |
| Every fixed-rank cyclotomic module | Length approximation \(o_r(n)\) for every rational-target CVP and all ordinary successive minima | One uniform algorithm, with time \(2^{O_r(L^2w(n))}\operatorname{poly}_r(\beta)\), \(L=\lceil\log_2(2n)\rceil\), for any efficiently computable integer \(1\le w(n)\le L\) tending to infinity. This is an approximation guarantee. [Theorem D](INTRODUCTION.md#unconditional-results-and-the-separate-coverage-premise) |

All returned words are checked in the original lattice and metric. Completeness of the quantum lists has the stated bounded error; exact filtering does not turn a possibly incomplete list into a certificate of absence.

The complete-ball theorem yields exact SVP whenever its homogeneous list contains a nonzero word, and exact CVP whenever its affine list is nonempty. The uniform wrapper also reports completed exact-ball cutoffs whose worst-case normalized lower bound tends to infinity. No numerical growth rate for that cutoff is proved, and it is not shown to reach every input's minimum. A timeout gives no empty-ball conclusion.

**Exact search on a priced source.** The calibrated prefix tree in ordinary dimension \(N=rn\) costs \(2^{O_r(\log^2(2N))}\operatorname{poly}(\beta)[1+T(\mu_H)]\) at the working minimum; quantum backtracking square-roots the bracket. On a polynomial-size graph of original words, assume every allowed price covers a shortest word through its grade or one is cached. Quasipolynomial search also suffices if one admissible price admits only \(O(\log n)\) distinct squared lengths above the minimum through the minimum price cutoff, with polynomially many additional Galois orbits of Hermitian energies. Another search learns a residue reading along a shortest word's own digit path. When the competing next digits satisfy low-degree equations excluding its digit at each visited rank, every named affine fiber is either discarded or loses native rank. The cost includes false branches and the price search. Existence of such a source on every input remains open. [Original-word search bounds](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19o-exact-shortest-word-search-on-a-calibrated-score-graph)

**Tensor sections and readout.** At degree \(16N\), a proper canonical section contains every shortest-word tag on a rational quarter-turn lattice of rank \(N\ge128\). At sufficiently large polynomial degree, a circuit tests the span at a specified original grade and reads a verified word on acceptance. On every positive rational Gram, an aligned orthogonal section gives an explicit source covering the shortest words. Nearest-integer corrections remove its tail coordinates while retaining polynomial-cost preparation of raw tensor powers with the specified polynomial weights. The cost includes their numerical degrees. The expected time to read a shortest word still depends on its acceptance probability. [Physical tensor preparation and original readout](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#a-shortest-vector-tag-below-the-tensor-determinant-scale)

## A universal approximation family and its exact-search requirement

Every positive rational marked lattice of fixed native rank \(r\) and dyadic degree \(n\ge2\) reduces to a Euclidean lattice of the same rank and degree with one split-prime congruence. An expected classical polynomial-bit construction supplies a prime \(p\equiv1\pmod{2n}\), an element \(a\) of order \(2n\) modulo \(p\), and an explicit module isomorphism \(A\) onto
\[
 P=\left\{z\in\mathbb Z[\zeta_{2n}]^r:
          \sum_{i=1}^r c_i z_i(a)\equiv0\pmod p\right\}.
\]
The objective on \(P\) is the sum of the squares of its ordinary integer coefficients. After clearing a common denominator in the source Gram, write \(q\) for the resulting integral squared-length form, \(\mu\) for its minimum, and \(B\ge1\) for the grade of a known nonzero source word. With \(\epsilon=1/[16(B+1)]\), the construction gives a common scale \(s>0\) such that
\[
       (1-\epsilon)sq(x)\le\|Ax\|^2\le(1+\epsilon)sq(x).
\]
Since \(\mu\le B\) and the next distinct source grade is at least \(\mu+1\), every shortest target vector decodes to an original shortest vector. A target vector within the factor \(1+1/[2(B+1)]\) of the target minimum in **squared length** also suffices:
\[
 \left(1+\frac1{2(B+1)}\right)(1+\epsilon)\mu
                    <(1-\epsilon)(\mu+1).
\]
The required precision has polynomial binary length. The prime can also be chosen so that any one coefficient magnitude of a shortest target word recovers an original shortest word up to signed rotation, even when the track and position are unknown. Obtaining one such magnitude remains part of the search. [Single-coefficient decoder](../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md#recovering-a-word-from-one-physical-coefficient) [Same-rank Euclidean reduction and grade-gap proof](../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md#binary-height-and-the-source-grade-gap)

Thus a universal approximation family is already acquired. The open complexity question is whether homogeneous, zero-centered shortest-vector search on these actual congruence lattices has uniformly quasipolynomial cost at binary prime height. A separate winner-preserving height compression makes the written target polynomial in \(n\) at fixed \(r\), independently of the original input length \(\beta\). That compression preserves exact shortest-word recovery; a general approximation-ratio transfer uses the direct metric sandwich above. For unary targets and sufficiently large \(p\), verified expected-quasipolynomial setup gives a radius \(\Delta=\Omega(p^{1/n}/n^3)\). At each threshold through the target incumbent, one polynomial-bit call tests the interval of radius \(\Delta\) about any specified normalized residue at the sibling root \(-a\). Rotated anchors give a search costing \(p^{1/2-1/n}\operatorname{poly}(n,\log p)\) after setup for sufficiently large \(p^{1/n}\). A rank-\(k\) projection gives an alternative with an explicitly counted address box. On inputs with \(\mu(P)\ge c n p^{2/n}\) and sufficiently large \(p^{1/n}\ge\sqrt n\) satisfying its decoding conditions, every such box has \(\exp(\Omega(n\log n))\) addresses even at the minimum. [Sibling-root interval test](../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md#intervals-at-the-sibling-root) · [Prime-height bound and original inverse](../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md#prime-height-independent-of-the-original-presentation)

The sandwich also preserves the difficulty measured by normalized minimum. If \(g(L)\) and \(g(P)\) are squared covolume roots in ordinary dimension \(nr\), restriction to the full determinant gives, with \(D_\epsilon=(1+\epsilon)/(1-\epsilon)\),
\[
 D_\epsilon^{-1}\frac{\mu(L)}{g(L)}
 \le \frac{\mu(P)}{g(P)}
 \le D_\epsilon\frac{\mu(L)}{g(L)}.
\]
A solver restricted to bounded normalized minima therefore cannot become universal merely through this near-isometry. A proposed tractable target family must cover the large normalized minima as well.

On **each original input**, fix an accepted split-prime determinant. Among \(S=n^{O_r(\log n)}\) phase and ordering seeds, at most \(\eta S\) miss a fixed original shortest word under the balanced coordinate and prefix-energy tests, for \(\eta=2^{-\lceil A(\log_2 n)^2\rceil}\) and any fixed \(A>0\). Thus one verified original word settles a positive cap test, and \(\lfloor\eta S\rfloor+1\) distinct certified negative seeds settle a negative test on that determinant. A timeout supplies no certificate. The remaining expected-time question is how often enough searches finish within budget, at every cap through the minimum on the given input. [Chart construction](../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md) · [Coverage and search costs](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19o-exact-shortest-word-search-on-a-calibrated-score-graph)

## What remains to close exact search

Two estimates would each suffice for uniform quasipolynomial exact search: a bound on \(T(\mu_H)\), or an affordable operation on every unresolved sublattice that returns a first or yields a proper child and prices all exceptions. The tensor reader needs sufficient first-shell weight. For an unshifted unary value \(b=\alpha x\bar x\) with \(0<q(x)<2\mu\), the primitive positive generator of its rational ray in \(\alpha I\bar I\) fixes \(b\). Search by this route still requires a first-bearing ray and a word representing its value. Several shifted readings can instead specify a low-dimensional original affine section. [Shifted projective readings](../research-audits/dyadic-single-row/AFFINE_HERMITIAN_PROFILE_SEARCH.md#original-sections-from-shifted-projective-values) The alternative correction \(tI\subseteq wR\subseteq I\) has parameters of polynomial bit length, although in almost every ideal class even the least parameter for a first exceeds \(\exp(\Omega(n\log\log n))\). [Hermitian content](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19-integral-content-supplies-a-second-cap-test) · [Unary corrections](FOURIER_CARRY_SAMPLING_AND_EQUATIONS_ON_AN_ORIGINAL_MINIMUM.md#an-affine-correction-containing-every-unary-shortest-word)

## Practical evidence

The general algorithms currently have analytical complexity bounds, not an end-to-end implementation or performance evaluation. The conservative common schedule in [Section 19D](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#parameters-confidence-and-the-actual-limitation) requires at least nine primes, 512 slots, and auxiliary rank at least \(2^{512}\), even for \(C\ge1\). This is a cost of that explicit schedule, not a lower bound for other algorithms; earlier small-radius constructions are smaller.

Exact worked examples and certificate-size improvements provide useful checks. For example, [Section 19L](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19l-exact-compatibility-across-physical-sections) gives a six-state certificate in place of a specified \(2^{50}\)-state residue recurrence. It does not measure the cost of the complete original-word algorithm.

A practical claim therefore still requires explicit feasible parameters, acquisition and readout costs, memory and quantum resource estimates, and reproducible original-metric results. No such claim is made here. A uniform quasipolynomial exact-search bound and practical validation remain separate outstanding objectives.
