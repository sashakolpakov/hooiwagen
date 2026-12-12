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

There are further exact algorithms under acquired, testable budgets. These include logarithmic-radius affine lists under the hidden integral-embedding condition, tensor-chart certificates, connected-support searches, and compatible physical splits. Their proofs charge acquisition, rejected branches, and original-coordinate recovery. Their respective conditions are not established for every input, so these results do not complete the unrestricted goal. [Theorem E](INTRODUCTION.md#unconditional-results-and-the-separate-coverage-premise) · [Chapter 47, Sections 19J–19M](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19j-tensor-search-with-a-checkable-original-metric-certificate)

[Section 19N](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19n-ordinary-readings-and-the-cost-of-their-integral-fibers) extends fixed-cap lists and approximation to integral fibers of ordinary linear readings on an integral marked parent, even when those fibers lose the cyclotomic action. Its cost includes their actual index and determinant. Subtracting an exact integral quotient cost can make a larger original cap affordable; a general bound on the residual is still missing.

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
The required precision has polynomial binary length. An algorithm polynomial in the numerical reciprocal accuracy \(2(B+1)\) would not, by that fact alone, meet the desired input-bit complexity. [Same-rank Euclidean reduction and grade-gap proof](../../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md#binary-height-and-the-source-grade-gap)

Thus a universal approximation family is already acquired. Its unresolved operation is homogeneous, zero-centered shortest-vector search on the actual congruence lattice at binary prime height. A separate winner-preserving height compression makes the written target polynomial in \(n\) at fixed \(r\), independently of the original input length \(\beta\). That compression preserves exact shortest-word recovery; a general approximation-ratio transfer uses the direct metric sandwich above. A table indexed by all \(p\) residues can exceed quasipolynomial time. [Prime-height bound and original inverse](../../research-audits/dyadic-single-row/SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md#prime-height-independent-of-the-original-presentation)

The sandwich also preserves the difficulty measured by normalized minimum. If \(g(L)\) and \(g(P)\) are squared covolume roots in ordinary dimension \(nr\), restriction to the full determinant gives, with \(D_\epsilon=(1+\epsilon)/(1-\epsilon)\),
\[
 D_\epsilon^{-1}\frac{\mu(L)}{g(L)}
 \le \frac{\mu(P)}{g(P)}
 \le D_\epsilon\frac{\mu(L)}{g(L)}.
\]
A solver restricted to bounded normalized minima therefore cannot become universal merely through this near-isometry. A proposed tractable target family must cover the large normalized minima as well.

A solver for a subset of the prime-kernel outputs would suffice if, **for each original input**, an independent capped trial produced and solved such an output with probability at least \(1/K\), and \(K\) times the trial cost fit the target bound. At failure tolerance \(\eta\), use \(\lceil K\log(1/\eta)\rceil\) trials, decode every candidate, verify membership and nonzeroness in the **original** lattice, and select its least original grade. One successful trial attains the original minimum. This route requires a per-input probability bound under the actual prescribed-class and metric-dependent sampler; abundance in a different distribution is insufficient. No such universal successful-output bound is established here.

## What remains to close exact search

An unrestricted result must acquire, from every permitted original input, either an affordable exact terminal containing a shortest word or a sequence of original-lattice refinements proved to reach one. Its bound must include every unsuccessful branch, intermediate height, quantum call, and final integral lift. A representation as a tensor section, a finite root reader, a computable orbit, or a verified candidate does not by itself supply this coverage.

The gap persists already for unary ideals whose squared minimum grows relative to their determinant scale. The fixed-radius theorem applies to those inputs, but its searched ball can contain only zero. The approximation theorem remains valid there without determining the exact minimum. The current manuscript does not prove a universal passing metric, a universal first-bearing chart, or a uniformly affordable refinement path.

## Practical evidence

The general algorithms currently have analytical complexity bounds, not an end-to-end implementation or performance evaluation. The conservative common schedule in [Section 19D](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#parameters-confidence-and-the-actual-limitation) requires at least nine primes, 512 slots, and auxiliary rank at least \(2^{512}\), even for \(C\ge1\). This is a cost of that explicit schedule, not a lower bound for other algorithms; earlier small-radius constructions are smaller.

Exact worked examples and certificate-size improvements provide useful checks. For example, [Section 19L](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19l-exact-compatibility-across-physical-sections) gives a six-state certificate in place of a specified \(2^{50}\)-state residue recurrence. It does not measure the cost of the complete original-word algorithm.

A practical claim therefore still requires explicit feasible parameters, acquisition and readout costs, memory and quantum resource estimates, and reproducible original-metric results. No such claim is made here. The unrestricted exact theorem and practical validation remain separate outstanding objectives.
