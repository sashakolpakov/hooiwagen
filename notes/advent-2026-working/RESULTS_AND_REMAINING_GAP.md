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

**Exact homogeneous search at a computed cost.** After frame setup, the prefix tree takes \(2^{O_r(\log^2(2N))}\operatorname{poly}(\beta)[1+T(\mu_H)]\), \(N=rn\), at the working minimum \(\mu_H\). Quantum backtracking square-roots the bracket. Screened split-prime cycle segments give a separate bound from compatible walks. On a product of genuine words, scalar moments decide the original grade and recover a shortest word at a cost set by the maximum grade and Gram cross rank. Joint moments of integral scores and grade-weighted features instead enclose each candidate grade in a tube around a computed plane. After moment acquisition, exact original search takes \(2^{O(h_*+1)}\) times polynomial work in the data and numerical score resolution. The dimension \(h_*\) includes earlier cells for empty grades. A half-field reading test instead recovers a shortest word when both rotations exclude a specified pattern of disjoint nonparallel pairs. Passing through the minimum requires \(\mu/s_1=O_r(\log^2 n)\) for logarithmically many pairs, even when the metric determines the readings. [Chapter 47, Section 19O](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19o-exact-shortest-word-search-on-a-calibrated-score-graph)

**Tensor sections and readout.** At degree \(16N\), a proper canonical section contains every shortest-word tag on a rational quarter-turn lattice of rank \(N\ge128\). At sufficiently large polynomial degree, a circuit tests the span at a specified original grade and reads a verified word on acceptance. Every positive rational Gram also gives a product box of distinct original words covering the firsts on which raw physical tensor powers with polynomial auxiliary-grade weights can be prepared at polynomial cost in their numerical degrees. A uniform expected-time algorithm still needs a source and reader with sufficient first-shell acceptance on every input. For the separate centered quotient source the exact first probability is \(m_1/(I-1)\), with \(m_1\) shortest words and period index \(I>1\) under the stated retention guard. Joint Voronoi tests can reduce that index, preserving a first in the quotient or among the saved words. [Physical tensor preparation and original readout](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#a-shortest-vector-tag-below-the-tensor-determinant-scale)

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
The required precision has polynomial binary length. An algorithm polynomial in the numerical reciprocal accuracy \(2(B+1)\) would not, by that fact alone, meet the desired input-bit complexity. [Same-rank Euclidean reduction and grade-gap proof](../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md#binary-height-and-the-source-grade-gap)

Thus a universal approximation family is already acquired. The open complexity question is whether homogeneous, zero-centered shortest-vector search on these actual congruence lattices has uniformly quasipolynomial cost at binary prime height. A separate winner-preserving height compression makes the written target polynomial in \(n\) at fixed \(r\), independently of the original input length \(\beta\). That compression preserves exact shortest-word recovery; a general approximation-ratio transfer uses the direct metric sandwich above. A table indexed by all \(p\) residues can exceed quasipolynomial time. [Prime-height bound and original inverse](../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md#prime-height-independent-of-the-original-presentation)

The sandwich also preserves the difficulty measured by normalized minimum. If \(g(L)\) and \(g(P)\) are squared covolume roots in ordinary dimension \(nr\), restriction to the full determinant gives, with \(D_\epsilon=(1+\epsilon)/(1-\epsilon)\),
\[
 D_\epsilon^{-1}\frac{\mu(L)}{g(L)}
 \le \frac{\mu(P)}{g(P)}
 \le D_\epsilon\frac{\mu(L)}{g(L)}.
\]
A solver restricted to bounded normalized minima therefore cannot become universal merely through this near-isometry. A proposed tractable target family must cover the large normalized minima as well.

On **each original input**, fix an accepted split-prime determinant. Among \(S=n^{O_r(\log n)}\) phase and ordering seeds, at most \(\eta S\) miss a fixed original shortest word under the balanced coordinate and prefix-energy tests, for \(\eta=2^{-\lceil A(\log_2 n)^2\rceil}\) and any fixed \(A>0\). Thus one verified original word settles a positive cap test, and \(\lfloor\eta S\rfloor+1\) distinct certified negative seeds settle a negative test on that determinant. A timeout supplies no certificate. The remaining expected-time question is how often enough searches finish within budget, at every cap through the minimum on the given input. [Chart construction](../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md) · [Coverage and search costs](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19o-exact-shortest-word-search-on-a-calibrated-score-graph)

## What remains to close exact search

Two estimates would each suffice for uniform quasipolynomial exact search: a bound on \(T(\mu_H)\), or an affordable operation on every unresolved sublattice that returns a first or yields a proper child and prices all exceptions. The tensor reader needs sufficient first-shell weight. For an unshifted unary value \(b=\alpha x\bar x\) with \(0<q(x)<2\mu\), the primitive positive generator of its rational ray in \(\alpha I\bar I\) fixes \(b\). Search by this route still requires a first-bearing ray and a word representing its value. The alternative correction \(tI\subseteq wR\subseteq I\) has parameters of polynomial bit length, although in almost every ideal class even the least parameter for a first exceeds \(\exp(\Omega(n\log\log n))\). [Hermitian content](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19-integral-content-supplies-a-second-cap-test) · [Unary corrections](FOURIER_CARRY_SAMPLING_AND_EQUATIONS_ON_AN_ORIGINAL_MINIMUM.md#an-affine-correction-containing-every-unary-shortest-word)

## Practical evidence

The general algorithms currently have analytical complexity bounds, not an end-to-end implementation or performance evaluation. The conservative common schedule in [Section 19D](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#parameters-confidence-and-the-actual-limitation) requires at least nine primes, 512 slots, and auxiliary rank at least \(2^{512}\), even for \(C\ge1\). This is a cost of that explicit schedule, not a lower bound for other algorithms; earlier small-radius constructions are smaller.

Exact worked examples and certificate-size improvements provide useful checks. For example, [Section 19L](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19l-exact-compatibility-across-physical-sections) gives a six-state certificate in place of a specified \(2^{50}\)-state residue recurrence. It does not measure the cost of the complete original-word algorithm.

A practical claim therefore still requires explicit feasible parameters, acquisition and readout costs, memory and quantum resource estimates, and reproducible original-metric results. No such claim is made here. A uniform quasipolynomial exact-search bound and practical validation remain separate outstanding objectives.
