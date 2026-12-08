# Frozen mixed-tensor and RANSAC acquisition protocol

Pre-execution design. No new acquisition or checker arithmetic has run.
Review all sources, seal once, then execute once. Preserve all earlier records.

The four inputs, order and caps are inherited unchanged from the certified
[normalized experiment](../normalized-norm-relation-acquisition/README.md):
native anisotropy, its dense integral transport, dense quartic graph, isotropic;
caps 1,1,5,4. The new solver receives original and normalized G,J, their exact
transport, the input-derived orbit chart/Hermitian inverse, and three primitive
relative quadratic columns. It receives no earlier relations, output lines,
short vectors or expected slopes. Each entire previous case process is charged
conservatively as cold preprocessing, separately from new incremental work.

The old graph bank already equals its full integer-valued quadratic lattice
(a coefficient unit minor certifies this). Saturation alone cannot repair its
125/92 strict-test obstruction. This experiment changes the polynomial space.

## Fixed new operations

1. Form all six mixed products F_i F_j, i<=j, of the three relative quadratic
   columns. Reacquire the local degree-two product-reference kernel using the
   permanent of each 2-by-2 covariance block divided by two, its relative norm,
   and a symmetric-square Vandermonde transport. This is not a product of old
   coefficient norms. The independent ambient contraction uses the bracket
   in the mathematical audit divided by 256.
2. Evaluate at all 495 nonnegative integer points in eight variables of total
   degree at most four. The 990-by-12 real evaluation matrix supplies its full
   row lattice by HNF. Its inverse basis acquires the complete integer-valued
   Gaussian polynomial lattice, by the Newton finite-difference identity.
   Save exact integrality, normal-form, Gram and multiplication-by-i evidence.
3. Sparse tensor hypotheses: with seed 2026120607 plus case index, draw eight
   ordered distinct pairs from the four input-derived columns C_0,C_1,C_2,C_inf
   (C_a=Norm_rel(z1-a*z2), C_inf=Norm_rel(z2)). Clear each product's proved
   coefficient denominator only; record all repeated draws and exact norm
   tests. Accepted hypotheses enter the known-zero lattice. This is a small
   sparse-support test, not a numerical embedding or a probabilistic certificate.
4. Close certified zeros with exact primitive quotient lifts, paired i images,
   Schur complements and delta-3/4 Gram-LLL (20,000 iterations per call). At
   most twelve rank increases occur. Every accepted integer-valued lift has
   conditional squared norm times cap^4 strictly below one. Store each lift,
   quotient Gram, projection, LLL record and strict test. A failed LLL proposal
   is a decline; only a verified GS floor rules out the entire current quotient.
5. Search the whole two-slope product family in the acquired relation space.
   Its raw coordinates are [1,e1,e1^2-2e2,e2,e1*e2,e2^2]. Infinity times one
   factor uses [0,0,1,0,e1,e1^2], and infinity squared is the last coordinate.
   For the finite chart use at most eight RANSAC trials with three random
   integer combinations, coefficients 0..63, of all membership quadrics.
   Use a separate RNG seeded 2026120707 plus case index. Verify full consensus
   by the exact Rabinowitsch test for every original equation. Retain every
   failed compression and its operation counts. Complete finite samples use
   zero-dimensional elimination or the six complex slices e1/e2 in {0,1,2}; a common
   complex curve of degree at most two must meet one such slice. This is not
   a real-sampling assertion. Empty and all-zero
   systems are handled explicitly. Every accepted sample is checked in every
   original equation. Unsupported library algebra is a recorded decline.
6. Acquire the sample's joint number field, a rational resultant annihilating
   both slopes, and all its roots in Q(zeta8). Their saturated E-lines give a
   safe complete cover for that accepted product (all conjugate roots are
   retained). Outside-field roots supply no E-rational line. Infinity factors
   always retain the infinity line. No child SVP is performed.

The mathematical compression success bound concerns exact fitting of an
already acquired relation family. It does not guarantee bank acquisition.
Any unsupported sampler/field operation is reported, not granted that bound.
At this six-column scale a Johnson--Lindenstrauss sketch adds no meaningful
cost advantage; exact compact Grams validate every sparse hypothesis.

## Fixed limits and evidence

45 seconds per case, including imports and serialization; 90 seconds for the
independent checker; 300 seconds for the aggregate process group. Fixture
copying, hashing and inherited cold preprocessing are reported separately.
Exclusive atomic phase records preserve completed work after timeout. All
exceptions, timeouts, unsupported branches and failed random trials remain.
The first run is not retried or retuned. Prior optimizer mains are never run.

Count evaluations, field contractions, HNF dimensions, sparse hypotheses,
all LLL work, closure ranks, Groebner/consensus/sampling/factorization calls,
bit heights and wall time. Native-library internal steps are not fabricated.
The independent checker imports no new solver, reconstructs evaluation and
kernel data, certifies the full value lattice and all closure implications,
checks every accepted family polynomial/cover and original-coordinate line,
and binds the unchanged physical controls and saved preprocessing records.

This tests input-only mixed tensor acquisition and exact RANSAC certification.
It does not prove uniform capture or a global quasipolynomial SVP algorithm.
