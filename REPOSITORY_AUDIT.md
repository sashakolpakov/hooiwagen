# Repository audit and working research description

The objective is a uniform quasipolynomial quantum algorithm for exact Euclidean SVP on integral lattices of fixed ring rank over growing power-of-two cyclotomic fields. The input includes a Gram matrix and the cyclotomic action. Arbitrary invariant metrics, nonprincipal modules and hidden coordinates belong to the objective.

The repository has complete reductions of that objective, substantial exact algorithms on recognizable classes, and many conditional reconstruction and search tools. The uniform running-time theorem remains unproved. The recurring missing step is acquiring enough information about one minimum from the original input within the claimed budget. Depending on the approach, this information is a Hermitian value, a lower-field line, a compatible residue, an affordable counting path, or a quantum state with sufficient mass on improving vectors.

The recent decoder becomes stronger when combined with older results. Arbitrary ramification at two can be handled without charging its exponent to the exponential parameter. A hidden subfield can absorb arbitrarily large and numerous odd prime factors. Only the residual odd factor is charged. This reconciliation supplies a larger exact algorithmic class, while the general-input reductions identify the remaining optimization problem.

Two input-to-minimum results proved after the initial audit are relevant to the frozen experiments. At ring rank one, the Gram matrix and marked action suffice to recognize a coefficient basis with squared-metric condition number at most any fixed \(\kappa<17+12\sqrt2\) and list the full shortest shell in expected zero-error quantum time \(\exp(O_\kappa(\log^2 n))\operatorname{poly}(\beta)\). The same bound permits an unknown fractional ideal with both commensurability indices quasipolynomial of the form \(\exp(O(\log^2 n))\). Retrospective exact certificates place all twelve frozen nonprincipal metrics in this class at \(\kappa=32\), including the five prospective failures of the ramified selector. The certificates check the hypotheses with classical arithmetic. The earlier measurements and their failure counts still describe the frozen selector. A separate deterministic classical result treats arbitrary-placement trinomials of quasipolynomial primitive height, and arbitrary heights outside at most one placement orbit per magnitude triple. [Hidden-basis theorem](manuscript/dyadic-decoding/hidden-window.tex) · [Frozen-input certificates](experiments/frozen_metric_windows.py) · [Trinomial algorithm](manuscript/dyadic-decoding/trinomial-svp.tex) · [Placement theorem](manuscript/dyadic-decoding/trinomial-placements.tex)

## Coverage

The initial inventory contained 863 top-level research notes, approximately 1.535 million words, 860 experiment Python files, 28 PARI/GP files, and 64 local Lean source files. Every note was screened through its stated claims, opening description, explicit unresolved dependencies and source links. Four parallel reviews followed the central proof chains. New manuscript sections were reviewed during the audit. This is a repository-wide claim and dependency audit with detailed checks of the central arguments. Independent line-by-line verification of every proof remains outside the work completed here. [Complete source index](REPOSITORY_RESULT_INDEX.md)

Detailed checks covered the graph reduction, search from numerical minima, determinant and shifted-value bounds, prescribed-norm recovery, small-index and near-isometry comparisons, the signed-prime decoder, its basis implementation, binary ramification, the unified subfield theorem, Jacobi transport, and the denominator certificate. Conditional constructions are assessed by their stated inputs and total-cost obligations.

## Complete reductions of the original objective

**One free graph suffices for the whole input class.** At fixed rank \(r\), a deterministic polynomial-time reduction produces
\[
\Gamma_H(Q)=\{(x,y)\in R^{2r}:y=Hx\bmod QR\}
\]
in ordinary coefficient length. Here \(Q\) is a power of two and \(H\equiv I\bmod2\), hence \(H\) is a unit modulo \(Q\). Every graph minimum decodes to an original minimum. The conductor stays fixed and rank becomes \(2r\). Even the benchmark with one split prime of size about \(2^{n/4}\) reduces to a rank-two graph with numerical modulus \(Q=O(n^5)\). Freeness, metric and coordinate assumptions have therefore been removed from the formulation of the remaining optimization task. Small modulus and invertibility leave the coupling among coordinates intact. [Reduction](DYADIC_GRAPH_LIFT.md)

**Numerical minima suffice for vector recovery.** At most \(\log_2n\) exact minimum-value queries recover one shortest vector, using lower fields in the same tower, ring rank at most \(\max(r,2)\), and polynomial additional arithmetic. An invariant perturbation identifies a field line containing a minimum. The algorithm restores the original metric and descends. An exact numerical optimization theorem on the full input class would complete vector recovery. These queries change metrics and modules, so a coefficient-prime solver alone cannot answer them. [Proof and replay](INVARIANT_SEARCH_TO_VALUE.md)

**Prescribed-value reconstruction is already more capable than value acquisition.** The norm algorithms recover vectors beyond the scalar-acquisition regime. A degree-128 minimum of energy six has 128 raw prime orientations covered by four certified reconstruction calls after its Hermitian value is supplied. The prime and evaluation root still have to produce that value. Quaternion, slope, tensor and projective formulations similarly give exact reconstruction or lower-dimensional optimization after specified auxiliary data have been obtained. [Reconstruction](DYADIC_NORM_COMPLETION.md) · [Larger support ranges](DYADIC_NORM_SUPPORT.md) · [Degree-128 example](FROBENIUS_ALLOCATION_SUPPORT.md) · [Quaternion formulation](QUATERNION_IDEAL_DESCENT.md)

An earlier coefficient reduction preserves the original ring rank and reduces arbitrary metrics to one coefficient submodule using the integer energy gap. A different normal form gives the primitive search problem a certified condition number at most 101 and a polynomial numerical radius in a rational invariant subspace. These results already control coordinates, conditioning and numerical range. The remaining integrality and simultaneous congruence constraints carry the difficulty. [Same-rank coefficient reduction](COEFFICIENT_REDUCTION.md) · [Conditioned normal form](CONDITIONED_ODD_CODE.md)

## Strongest combined classical decoder

Write \(R=\mathbb Z[\zeta_{2n}]\), \(q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/n\), and
\[
M(H)=\prod_P p(P)^{|v_P(H)|}.
\]
For a dyadic divisor \(d\mid n\), let \(E=\mathbb Q(\zeta_{2d})\).

From the Gram matrix and marked action, the unified algorithm tests whether some odd-supported fractional ideal \(H\), with \(M(H)\le X\), makes \(I/H\) admit a metric-preserving semilinear action of a generator of \(\operatorname{Gal}(K/E)\). On success, exact SVP and arbitrary rational-target CVP take deterministic time
\[
2^{O(d)}X^{O(1)}\operatorname{poly}(n,\beta).
\]
The test constructs the coordinates. A factorization, generator, subfield presentation and short vector are unnecessary as auxiliary inputs. Powers of the ramified prime are unrestricted. The proof recovers \(I=w\pi^r ARH\), uses small-dimensional exact solvers within \(E\), and combines odd congruences with a repeated-root binary recurrence. This joins the older isometry and ramified-block machinery to the new bound on simultaneous odd congruences. [Unified proof](manuscript/dyadic-decoding/block-descent.tex) · [Older block transfer](RAMIFIED_BLOCK_TRANSFER.md) · [Ramification recurrence](manuscript/dyadic-decoding/ramified.tex)

A concrete consequence is easy to state. In degree \(n\ge32\), allow arbitrary signed prime-ideal powers above every odd rational prime except
\[
p\equiv1,31,63\pmod{64}.
\]
There is no bound on the sizes, multiplicities or number of these allowed factors. Allow any signed power of the prime above two. The odd factors descend to degree 16. Add residual odd factors with total cost \(X\). Exact SVP and CVP take \(X^{O(1)}\operatorname{poly}(n,\beta)\). The 29/32 fraction concerns congruence classes, whereas sampling ideals by absolute norm is a different distribution. This deduction uses prime descent and the unified theorem, without a class-number hypothesis. [Descent criterion](manuscript/dyadic-decoding/descent.tex)

More generally, a standard subfield of degree \(d\ge4\) absorbs factors in a fraction \(1-3/(2d)\) of the odd residue classes modulo \(4d\), when that conductor lies in the field. Taking \(d=O(\log^2n)\) preserves a quasipolynomial bound. A residual split factor can give the whole ideal trivial Galois stabilizer. Common descent of the entire ideal can consequently fail even in this algorithmic class.

The ordinary coefficient-basis decoder gives \(O(nW)\operatorname{poly}(\beta)\) for one witness, with \(W\le M(I)^2\). The ramification refinement gives \(O(nW_{\rm odd}^3)\operatorname{poly}(\beta)\), with \(W_{\rm odd}\le M_{\rm odd}(I)^2\). Ordinary cut width can be large for a ramified ideal that the binary recurrence handles cheaply. [Basis theorem](manuscript/dyadic-decoding/basis-trellis.tex)

## Earlier results that remain relevant

| Result family | Strongest useful conclusion | What controls the cost |
| --- | --- | --- |
| Integral rank-one inputs at cap two | Deterministic polynomial decision and a shortest witness for squared length at most two, directly from the input | The cap is fixed, with a correct negative answer outside it |
| Arbitrary invariant rank-one metrics | Quantum enumeration through \(B<c_0g\), \(c_0=1.73345844\ldots\), \(g=(\det G)^{1/n}\), including nonprincipal modules | Normalized minimum or cap |
| Rational shifted cap | Full ball through \(B/g\le1.7342\), including equality, when \(B\) belongs to the Hermitian value ideal | Arithmetic membership of the cap and its size |
| Recursive near-isometry and oblique overideals | Hidden, indecomposable and nonprincipal exact families with normalized minima growing as a power of degree | Constructible descent tests and total budget |
| Small-index coefficient modules | Classical quasipolynomial full-shell recovery at every cyclotomic conductor in supplied bounded-distortion coordinates | Index and distortion, with additional rank-one recognition results |
| Short Galois-class relations | Classical polynomial full-ball recovery at fixed energy when bounded-weight operators determine the valuations | Relation weight and unresolved valuation dimension |
| Craig lattices | Polynomial exact SVP at depth \(k\mid p+1\), \((p+1)/k\ge4\), including \(k\) linear in dimension. Arbitrary-target CVP at logarithmic depth is quasipolynomial | Explicit depth arithmetic for SVP, and depth for the general decoder |

The determinant-cap rows acquire a Hermitian value before reconstructing its vectors. The cap-two classification is an unconditional bounded-decision algorithm on every integral rank-one input. [Cap-two theorem](SMALL_ENERGY.md) The shifted theorem uses auxiliary polynomial degree 200,000 and has large fixed constants. Higher rank has projector and binary-form results measured by the Hermitian value ideal, whose scale differs from the determinant scale of the whole lattice. [General cap](TRACE_BOUND_EXACT_SVP.md) · [Shifted cap](SHIFTED_TRACE_BOUND_EXACT_SVP.md) · [Higher rank](PROJECTOR_NORM_RECOVERY.md)

The sharp binary chain attains normalized minimum \((n/2)^{0.2075187496\ldots}\). The repo also has a nonprincipal seed with an explicit overideal repair and growing families. These variable-metric results retain a role after coefficient decoding improves. Conversely, the signed-prime theorem contains the old canonical rank-one small integral-index class because \(M(J)\le N(J)\), and adds arbitrary-target CVP and large residue-degree ideals. All-conductor, higher-rank and distorted-metric results have additional scope. [Sharp family](SHARP_BINARY_NEAR_ISOMETRY.md) · [Nonprincipal repair](OBLIQUE_OVERIDEAL_DESCENT.md) · [All conductors](CYCLOTOMIC_SVP_BOUNDS.md) · [Galois relations](SHORT_GALOIS_CLASS_RELATIONS.md)

Craig's construction supplies a separate natural-lattice result. The instance \(p=1009,k=202\) has dimension 1008 and certified squared minimum 404. The proof combines the classical lower bound with two completely split Dickson-polynomial fibres. Priority for the broader \(k\mid p+1\) deduction remains unresolved. [Construction and attribution](CRAIG_LATTICE_MINIMA.md) · [Exact decoder](CRAIG_LATTICE_DECODING.md)

## Jacobi and denominator results after reconciliation

The designated half-set of split-prime checks has a generator \(a\) with \(a\bar a=p\). Exact arbitrary-target CVP becomes division, rounding and multiplication after a polynomial-bit generator computation. Adding or deleting \(s\) checks leaves a residual fractional ideal of cost \(p^s\), giving classical CVP and SVP in \(p^{O(s)}\operatorname{poly}(n,\beta)\).

Deleting checks has two stronger consequences.

* For \(p^s<1.23^n\), the squared minimum is exactly \(p\) and every shortest vector is one of the \(2n\) rotations of \(a\).
* For \(p^s\le1.7342^{n/2}\), the complete shortest shell is recoverable in quantum quasipolynomial time, even when it changes. The older shifted-value theorem strengthens the previously advertised \(c<1.73345844\ldots\) range.

For the second assertion, division by \(a\) gives \(D^{-1}\supset R\), with \(N(D)=p^s\). It contains 1, so \(\mu\le1\), and its value ideal contains the rational cap 1. Its determinant scale is \(N(D)^{-2/n}\). The shifted theorem applies when \(N(D)^{2/n}\le1.7342\). Clearing Gram denominators scales the metric and cap together. This argument applies to every integral denominator ideal \(D\). Arbitrary-target CVP retains its separate bound. [Jacobi formulas](JACOBI_HALF_SYNDROME_SVP.md) · [Shell certificate](DENOMINATOR_SHELL_REFINEMENT.md) · [Shifted theorem](SHIFTED_TRACE_BOUND_EXACT_SVP.md)

One additional check gives the positive split-prime problem after similarity. For general conjugate-pair choices, the self-dual analysis identifies cubicity through ideal classes. It also represents any unimodular rank-one class by one pair switch at a suitable split prime. Efficient acquisition of that prime and its data remains open. [Self-dual analysis](manuscript/dyadic-decoding/selfdual.tex) · [Simultaneous cubicity](manuscript/dyadic-decoding/selfdual-primes.tex)

## The obstruction to combining everything into a uniform algorithm

The benchmark
\[
P=(p,\zeta-\omega),\qquad 2^{n/4}\le p<2^{n/4+1}
\]
already has a coefficient metric, known coordinates and one congruence. Its determinant scale tends to \(\sqrt2\). Its squared minimum is at least three, so the current fixed determinant caps eventually lie below every nonzero vector. For almost every prime in this interval the minimum grows linearly with \(n\). Slightly raising a fixed cap leaves that asymptotic gap. [Native bound](SIGNED_JOHNSON_JOIN.md) · [Density and widths](manuscript/dyadic-decoding/limits.tex)

Several proposed shortcuts have precise obstructions.

* Every rational Cartesian similarity of a single-check ideal has minimum achievable peak cut width \(p\). Independently weighted orthogonal axes help on individual inputs, but almost every prime in the exponential interval still forces exponential width. Energy-pruned membership tables also have large live-state lower bounds on specified families. These statements concern representations retaining all feasible completions. [Width proofs](manuscript/dyadic-decoding/limits.tex) · [Live states](LIVE_SPLIT_PRIME_TRELLIS.md)
* Dense canonical unimodular classes have normalized minimum of order \(n\). A comparison with orthogonal components of dimension at most \(m\), with both commensurability indices at most \(H\), satisfies \(\mu/g\le\max(4m,8\log_2H)\). Small blocks and quasipolynomial indices cannot cover every such input. [Dense classes](IDEAL_CLASS_MINIMUM.md) · [Comparison bound](COMMENSURABLE_ORTHOGONAL_SVP.md)
* The released canonical filtration of a rank-one cyclotomic module has no nontrivial saturated term. Restricting scalars preserves its Euclidean lattice. Repeated requests for that filtration therefore do not construct the missing minimum-containing line. [Definition audit](ARCHITECT_REVIEW.md) · [Published scope](PUBLISHED_BOUNDARY.md)
* Some explicit proposed samplers have zero success on certified examples. Other proposals have exact circuits but still require a spectral, overlap or contraction bound. [Rejected basis family](experiments/profile_cover_counterexample.md) · [Reflection proposal](ANCHOR_GREEN_PROPOSAL.md) · [Moment-recovery dependency](ROBUST_MOMENT_RECOVERY.md)
* Arbitrary prescribed-norm decision has a hardness reduction with polynomial advice, even with factorization data supplied. Its constructed energies exceed the first shell, so its scope exceeds minimum-value acquisition. [Hardness and scope](PRESCRIBED_NORM_HARDNESS.md)

For every native input the strongest recorded quantum time bound remains exponential, \(2^{(0.140412+o(1))n}\) with exponential space, alongside a slower polynomial-space route. A polynomial test decides whether the minimum is three. In the degree-64 complete prime window the minima are three, four or five. Such energies admit elementary \(n^{O(\mu)}\) enumeration and offer limited evidence about the linear-energy regime. [Quantum bound](SIGNED_JOHNSON_JOIN.md) · [Polynomial-space route](AFFINE_PHASE_BRIDGE.md) · [Complete window](SINGLE_CHECK_TERNARY_SHELL.md)

## How the remaining research programs fit

| Program represented across the notes | Established operation | Obligation still needed for uniform exact SVP |
| --- | --- | --- |
| Finite quotient, trellis and coefficient-tree algorithms | Exact optimization with the original congruences and a measured state cost | A bound on that cost, or a way to acquire one optimum without retaining all completions |
| Slope ideals, quaternion norms and projective windows | Exact reconstruction or lower-degree search from algebraic guides | An inexpensive input-generated family containing a guide for one minimum |
| Adaptive anchors, agreements and artificial symmetries | Valid improving moves and several complete parameterized search procedures | A bound on depth, branching and coverage for the actual initialization rule |
| Moment, histogram, reciprocal and tensor readouts | Recovery from explicitly priced moments or low-dimensional representations | Acquisition of the joint moments or representation while enforcing original membership |
| Gaussian, phase, Gibbs and reflection constructions | Exact identities, finite circuits and conditional recovery estimates | Normalization, initial overlap, transport or contraction bounds for the actual input distribution |
| Isolation, affine and polynomial selection | Correct selection when a suitably bounded source or feature space is available | A uniformly affordable source that retains a minimum |

These obligations account for much of the apparent proliferation of results. A new representation can solve a local obstruction while leaving the same global acquisition task. The complete index records the individual notes. The following examples expose the cost accounting explicitly. [Coefficient tree](COEFFICIENT_TREE.md) · [Adaptive agreement](ADAPTIVE_AGREEMENT_SEARCH.md) · [Projective prediction](PROJECTIVE_RESIDUE_DESCENT.md) · [Moment recovery](ROBUST_MOMENT_RECOVERY.md) · [Reflection walk](ANCHOR_GREEN_PROPOSAL.md) · [Algebraic selection](ALGEBRAIC_CHART_SEARCH.md)

A further restriction follows by combining the existing oblique-descent and sharp-binary inequalities. At an overideal edge of index \(h\) in dimension \(m\) that preserves the minimum, \(\rho(I)=h^{-2/m}\rho(E)\). The binary metric test bounds \(\rho(E)\le(2/\sqrt3)\rho(\text{child})\). Multiplying down a tower to fixed terminal dimension gives \(\rho(I)=O(n^{0.207519\ldots})\), even if the search permits arbitrarily large defect indices. The linear-density families therefore require following a higher shell of at least one overideal, or a different descent rule. This is a derived limitation of the minimum-preserving binary architecture. [Sharp edge bound](SHARP_BINARY_NEAR_ISOMETRY.md) · [Overideal retention rule](OBLIQUE_OVERIDEAL_DESCENT.md)

## Evidence and implementation status

All 876 local Python files present in the final experiment, proof-driver and manuscript scan passed syntax parsing. The two selected Lean files for graph energy transport and weak scalar collapse compiled again with warnings as errors. Their scope is the specific encoded lemmas. The saved upstream audit records 248 named statements and explicitly records that uniform exact SVP was not verified. The hash comparison found the core recorded sources intact, with an older trace audit's shared Audit.lean hash superseded by later edits. Most current exact-SVP results are mathematical arguments and finite certificates. [Reproduction scope](REPRODUCING.md) · [Local scope](lean/trace_norm_audit.json) · [Upstream scope](research_sources/published_audit.json)

The shifted-cap certificate reran with bound \(-11.6095280797273600\) rigorously enclosed. The search-to-value replay reran through five numerical queries on the degree-32 rank-two instance and returned original vectors of squared length three. It supplies the numerical oracles by exact enumeration. Independent checks of the basis decoder agreed with exact references on 81 rational-basis cases. The Craig examples were rerun. The new ramified decoder also passed its exact comparisons for positive and negative dyadic valuations in degrees two, four and eight, including mixed odd factors and rational targets.

Recent large-degree timings mostly measure specialized supplied-check decoders. The general basis implementation has smaller exact tests. The 18-state degree-1024 example has a direct checkerboard decoder. Sparse exact search beats dense state enumeration on the mixed 17/257 example. Hidden-coordinate prescribed-generator recovery has no growing-family end-to-end benchmark here. The manuscript now also includes a general ramified basis decoder and a small supplied-chart check of the unified block theorem. A growing benchmark starting from hidden coordinates remains to be done. [Timing assessment](CYCLOTOMIC_DECODING_ASSESSMENT.md) · [Ramified basis decoder](manuscript/dyadic-decoding/ramified_decode.py)

Eight research-note references point to absent files. They name FAILED_SIGNED_PREFIX_RESPONSE.md, SAME_PARENT_HALF_SYNDROME_CUTS.md, MODULAR_FOURTH_TENSOR_LIFT.md, SPECTRAL_PREFIX_NORMALIZATION.md, GAUSSIAN_HALF_SUPPORT_COUNTS.md, GUARDED_FOREIGN_SUPPORT_CUTS.md, ENRICHED_OVERFLOW_WALSH_LIMIT.md, and DYADIC_RATIO_LOG_JOIN.md. Claims relying essentially on those constructions require locating their sources or supplying the missing argument. The central theorem chains above have accessible sources.

## Decisions for the next research cycle

**Prioritize acquisition of one minimum at high normalized energy for the original uniform goal.** The search-from-value reduction and prescribed-value reconstruction already exist. The next useful theorem must start from \((G,J,B)\), or from the input-generated free graph, and bound the total cost of finding one minimum-containing object. That includes unsuccessful trials, auxiliary-data construction and descendant bit lengths.

Two existing approaches make this target concrete.

1. Construct polynomially many lower-field submodules from the input, with ranks bounded independently of degree, retaining at least one minimum at each recursive level. Polynomial bit size throughout the logarithmic-depth tower would give quasipolynomial total time. Dense-class and delayed-shell examples must enter the proof. Retaining only child minima already has explicit failures. [Cover target](ARCHITECT_REVIEW.md) · [Delayed matches](CONDUCTOR_SQUARE_ROOT_LIFTS.md)
2. For the single-check benchmark, fix an actual counting procedure and prove that an inverse-quasipolynomial fraction of the first shell follows affordable positive prefix paths. The existing selector then finds a minimum without pricing every branch or proving every lower shell empty. Its finite example leaves uniform coverage open. A coverage theorem for that specified procedure, or a counterexample rejecting it, would advance this route. Solving the benchmark alone still needs a further reduction to resolve every fixed-rank input. [Selector and missing bound](POSITIVE_PATH_SELECTION.md)

**For a stronger completed algorithm on natural families, develop the unified block implementation.** Its proof already removes dyadic multiplicity and the cost of all factors absorbed by the recovered subfield. Exercise the actual basis-to-block construction on mixed inputs whose block dimensions and minima grow, and charge setup as well as search.

**For experimental triage, freeze the rule and measure coverage on held-out failures.** Include nonprincipal unimodular examples, the zero-success sampler example and increasing-degree native prime ideals. Record mechanism activation, which minima it reaches, unsuccessful work and an independently certified optimum when available. A concrete full-input test uses fresh invariant metrics on the degree-32 order-17 ideal class, with the full first shell certified before evaluating a frozen selector. Keep every timeout and failed certification in the record. The existing 48-prime prospective scan never activated its four-anchor branch, so it supplies no success rate for that branch. [Nonprincipal family](SHORT_GALOIS_CLASS_RELATIONS.md) · [Prospective validation](CONDUCTOR_PROSPECTIVE_VALIDATION.md)

**The first frozen acquisition test is now complete.** Eight deterministic LLL anchors and their quartic pair spaces cover nine of ten degree-32 inputs, with every successful case already covered by the anchors. A fresh nonprincipal metric has exact minimum 100, while all 212 distinct selected children have minimum at least 109. Independent span equations exclude all 64 global minimizers. Using all 32 LLL columns or separately doubling the subfield degree still misses the entire shell. Across the corpus, 617 of 1,223 completed children are nonoptimal, and no search exhausts its budget. The pair stage adds one minimum orbit on the canonical control through projected grades \((1,2)\), confirming the need for later projected shells while exposing a separate failure to acquire a containing space. A successor needs a new coverage mechanism on this saved input. [Frozen rule, complete measurements and next-step implications](LOWER_FIELD_ACQUISITION_EXPERIMENT.md)

**A ramified successor repairs that input and fails its untouched test.** For each \(0\le j<n\), rerun deterministic LLL on \((1-\zeta)^jL\), then take a quartic line through the best returned column. This finds 100 on the old failure, where layers three and four retain the true shell while excluding the old anchors. A separately frozen panel of eight fresh nonprincipal metrics produces only three exact successes, all already achieved by ordinary LLL. Five failures are independently certified. Four have every minimizer outside \((1-\zeta)L\), so no positive layer can return a minimum as a column. The fifth improves 99 to 92 while missing 90. All 256 reductions complete, with 253 nonoptimal outputs. This directs further acquisition work toward nonzero residue classes or different containing directions, with the total number of retained branches still to be bounded. [Complete follow-up](RAMIFIED_FLAG_HOLDOUT_EXPERIMENT.md)

Improving 1.23 or 1.7342 remains a defined arithmetic project. It offers limited movement toward the full linear-energy problem. The largest unresolved payoff is an input-generated construction that acquires one minimum while avoiding the all-completions width, all-value enumeration and child-minimum restrictions already identified in the repository.
