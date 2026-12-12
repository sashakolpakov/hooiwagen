# Independent results audit — 7 December 2026, 12:20 Toronto

**Result cutoff: 2026-12-07 17:20 UTC / 12:20 America/Toronto.** This is a new, unsealed report by the separately assigned audit agent. It assesses the saved working-tree sources and evidence available for that cutoff. The parent subsequently integrated links, prior-art credit, a zero-order complexity correction, and completed review wording for results already present at the cutoff; those editorial integrations are reflected here. They are not additional experiments or a newly completed global theorem.

**The global objective is not complete.** The published theorem already supplies quasipolynomial quantum approximation, canonical-filtration and sampling tools for arbitrary admissible modules, including nonfree inputs. It does not supply exact SVP. Using that proved approximation theorem, the repository now unconditionally acquires a compact, polynomial-degree invariant certificate for exact lattice membership in an incumbent ball, a split radical defining ideal, and at most twice the module rank many short dual orbit seeds. Quasipolynomial selection of the least-energy nonzero point remains unproved.

The strongest recent practical result is different: the saved degree-32 perturbed nonprincipal input now has **certified exact squared minimum 8**, with an original-coordinate word, from a complete nearest-neighbor transfer. The prior degree-eight input has **certified exact squared minimum 7**, from a predetermined power-256 relation and saturated child readout. These solve the named inputs, not the unrestricted family. No practical quantum implementation or uniform exact-SVP complexity theorem is demonstrated by those classical runs.

## Scope and evidentiary standard

The target takes a positive definite integral Gram matrix $G$, an integral isometry $J$ with $J^n=-I$, dyadic $n$, and ordinary dimension $N=rn$. It includes arbitrary invariant metrics, nonfree modules, nonprincipal ideals and arbitrary written bases. It must return a nonzero integer word in the **original** coordinates attaining the exact minimum, in $\exp((\log n)^{O(1)})$ times a fixed polynomial in original written bits, for the specified fixed or polylogarithmic rank regime. All acquisition, unsuccessful trials, descendants, classical readout and quantum work count. A promised subclass, a supplied useful chart, a compact circuit, or a successful fixed example does not complete this target. The local formal specification explicitly asserts no solver: [lean/Problem.lean](../formalization/Problem.lean).

This audit read substantial proofs, including the published input/time/output definitions and proof export; the global frame, interval and radical-ideal arguments; adaptive completion; full-input orbit generators; normalized trace images; exact grid/moment and gluing arguments; and older height-compression, graph, paired-frame, panel-transfer and packed-moment constructions. It also inspected saved result JSON and protocol/review descriptions for the two recent exact runs. It consulted the existing peer and practical reviewer for source locations, then checked the relevant saved sources directly.

**Nothing mathematical was executed or imported.** No producer, checker, verifier, experiment, Lean build, historical replay or candidate calculation was run. No frozen file or protocol was changed. This report does not claim a fresh hash audit, a fresh independent numerical certificate traversal, or line-by-line verification of every repository note and upstream proof dependency. “Saved verified” below means that the stored authorized run and its stored independent checks report verification, with the proof interface analytically inspected here. “Unconditional” means no unproved conjecture or successful-family promise is required for the stated operation; it does not mean the operation is already practical or formally mechanized locally.

## 1. What is imported from the source paper

The relevant paper is *Quasi-polynomial quantum algorithms for integral lattices and module lattices of small rank over power-of-two cyclotomic rings*, available in the pinned local [paper PDF](research_sources/formal-math/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf). The repository's source package uses “Galactic” in its title. Its pinned commit is `487d55985d80f85f6b749248c513ec43eae38336`.

The actual definitions admit rational positive Gram matrices and an integral isometric marking, without a free-module or coefficient-metric hypothesis. In particular the dual input is $(G^{-1},J^{-T})$, with the same ring degree and module rank. Since $J^{-1}=-J^{n-1}$, the dual action is integral. I checked these interfaces directly in [Notions.lean](research_sources/formal-math/lattices/PaperDefs/P01/Notions.lean), [PartTwo.lean](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean), and the proved [Modules.lean export](research_sources/formal-math/lattices/proof/QL/Papers/P01/Modules.lean), in addition to the detailed [source-scope audit](research-audits/global-unconditional-audit-2026-12-06/PAPER_BB_DUAL_PREPROCESSING_SCOPE_AUDIT.md).

Theorem B(b) supplies $N$ real-linearly independent original lattice words, with the **ordered length** bounds

\[
 \|y_j\|\leq \Phi_N\operatorname{nd}_j(L)
       \leq\Phi_N\lambda_j(L),\qquad
 \Phi_N=\frac{(\sqrt N+7)^2}{2\pi}<11N.
\]

Thus the first vector gives an approximate first minimum, while the last dual vector can be bounded using the last dual successive minimum. Independence is not full integer generation. These distinctions are essential to the new composition.

The stated running time has the form

\[
 2^{C\log^2((2n)^{C(r+1)^2}2^{C(r+1)^4})}\,\beta^C.
\]

It is quasipolynomial in $n$ for fixed or polylogarithmic $r$, with an absolute fixed exponent on written input bits. The zero-error interface is bounded-time **correct output or explicit failure**, correct with probability at least one half. Capped repetition amplifies success; repeat-until-success instead gives an expected-time guarantee. The printed sampler premise is discharged in the paper/formal development; the exported B(b) theorem has no unproved external sampler premise. These are imported mathematical algorithms, not quantum routines run by this workspace.

The paper does **not** supply the desired exact-SVP theorem. Its B(a) radius is a determinant-scale list-decoding guarantee; B(b) is approximate SIVP. Its integral-lattice results include exact norm-one detection and orthogonal decomposition, not minimization of an arbitrary positive integral form. Taking the list parameter toward one changes the auxiliary rank and cannot silently preserve the quoted fixed-rank cost. The repository's [published boundary](PUBLISHED_BOUNDARY.md) also gives an explicit separation for primitive nongenerators, including nonfree rank-one inputs.

The saved [published audit JSON](../references/published_audit.json) records 248 named theorem checks under Lean 4.34.1, with only `propext`, `Classical.choice` and `Quot.sound`, and explicitly records both `independent_comparator_nanoda_replay_performed=false` and `universal_worst_case_exact_svp_verified=false`. [PUBLISHED_BOUNDARY.md](PUBLISHED_BOUNDARY.md) records the prior 8,175-job local build. Those are historical validation records; this audit neither rebuilt Lean nor performed Comparator/nanoda replay. The recent Markdown corollaries are not thereby newly formalized.

## 2. Strongest new unconditional global results

### 2.1 A full dual frame and an exact finite membership locus

Let $\mu=\lambda_1(L)^2$ and $a=11N$. The primal B(b) call gives an original incumbent $v$ with

\[
 \mu\leq B=q(v)\leq a^2\mu.
\]

The dual call, combined with Euclidean transference, gives independent integral dual rows $d_i$ satisfying $\|d_i\|_{G^{-1}}\leq aN/\sqrt{\mu}$. Put them in a nonsingular integer row matrix $D$, set $K=\operatorname{round}(D^{-1})$, and $R=I-KD$. Then $I=KD+R$ proves that the rows of $D,R$ generate the **entire original dual**, even if $D$ has a large index. Rounding bounds their normalized widths by

\[
 \sqrt B\,\|a_j\|_{G^{-1}}\leq121N^4.
\]

No determinant-many cosets, principality assumption or saturated replacement of the original source is used. Exact rational inversion and normal forms have polynomial written-bit cost. This closes the earlier *supplied affordable frame* premise.

For $m=121N^4$, let $f_m(T)=\binom{T+m}{2m+1}$. The elementary endpoint product estimate gives $|f_m(T)|\leq1/[4(2m+1)]$ on $[-m,m]$. The polynomial

\[
 F_J(x)=\sum_j\sum_{k=0}^{n-1}f_m(a_jJ^kx)^2
\]

is integer-valued on the source, exactly $J$-invariant, has degree $484N^4+2$, and is strictly below one throughout the real cap ellipsoid. Its real zeros in that cap are **exactly** the original lattice points there. Full-dual generation forces original integrality; independence makes the locus finite. The circuit uses at most $2Nn$ ridge summands and $O(N^6)$ direct arithmetic operations, without expansion into all $N$-variable monomials. Original coefficient heights and all acquired output lengths remain charged.

The acceptance conditions use only the original incumbent, the integer generating identity, and exact rational dual-norm inequalities. They do not query the unknown minimum. This separation between provable acquisition and elementary certificate acceptance is a strong part of the result. The proof and two independent saved reviews are [global membership theorem](research-audits/global-unconditional-audit-2026-12-06/GLOBAL_BOUNDED_DEGREE_MEMBERSHIP_CERTIFICATE.md), [frame audit](research-audits/global-unconditional-audit-2026-12-06/GLOBAL_INTERVAL_FRAME_INDEPENDENT_AUDIT.md), and [full certificate audit](research-audits/global-unconditional-audit-2026-12-06/GLOBAL_MEMBERSHIP_CERTIFICATE_INDEPENDENT_AUDIT.md).

### 2.2 Radicality is established; minimum extraction is not

Keep the $N$ unpowered independent equations. In coordinates $y=Dx$, their quotient algebra is a product of copies of $\mathbb Q$, indexed by the integer interval grid. Adding the other equations deletes factors, so the complete ideal is radical, zero-dimensional and split. All surviving complex points are already rational, real and original-integral. The $N$ independent equations plus the one SOS generate this same ideal: in every rational factor a sum of squares vanishes exactly when all summands vanish.

This is stronger than mere finiteness or a real-locus assertion. It still does not acquire the potentially exponential list of factors, a multiplication-matrix basis, or an inexpensive minimum selector. The full locus can have $2^{O(N\log N)}$ points. The SOS alone is not asserted to define the same ideal over $\mathbb C$. Zero must be excluded explicitly in SVP readout. For integral $G$, the threshold $1\leq q(x)\leq T$ does so; an unscaled rational Gram has no unit energy gap. [Finite-grid algebra and sketch audit](research-audits/global-unconditional-audit-2026-12-06/FINITE_GRID_RADICALITY_AND_SKETCH_READOUT.md).

### 2.3 Two useful representation refinements

The **adaptive interval refinement** uses exact nearest-plane completion instead of entrywise rounding. Each residual has squared norm at most one quarter of the sum of the dual Gram–Schmidt squared lengths. This yields normalized width $O(N^{7/2})$. Per-row integer widths and an explicitly chosen small even power retain a strict summed bound below one, giving degree $O(N^{7/2}\log N)$. Independent equations remain unpowered for radicality. The adaptive grid can differ outside the cap. This reuses earlier nearest-plane residual ideas; it does not measure an implementation speedup or solve readout. [Adaptive theorem](research-audits/global-unconditional-audit-2026-12-06/ADAPTIVE_INTERVAL_FRAME_DEGREE.md) and [review](research-audits/global-unconditional-audit-2026-12-06/ADAPTIVE_INTERVAL_FRAME_INDEPENDENT_AUDIT.md).

The **short module-generator refinement** instead obtains at most $2r$ dual seeds whose at most $2N$ signed rotations generate the entire dual, with normalized width at most $121N^4$. Successive minima occur in $n$-element blocks. Greedy field-independent selection from the ordered approximate output gives a free orbit submodule $F$ of index

\[
 I=[L^*:F]\leq(11N)^N N^{N/2}.
\]

Uniform additive-quotient sampling of $r$ elements, followed by orbit-HNF acceptance, generates modulo $F$ with probability at least $1/[12(1+\log_2 I)]$. The bound is independent of $r$; its proof uses local freeness, CRT/Nakayama, finite-field spanning probabilities and dyadic cyclotomic residue norms. Smith sampling and verification require neither factoring nor enumerating $I$. Centering the samples in the orbit basis preserves quotient classes and bounds their norms. The centered coefficients have $O(N\log N)$ bits independently of original metric height, and signed rotation preserves that bound.

The resulting degree-$484N^4+2$ invariant membership SOS has at most **$2N$ scalar summands** and an $O(N^5)$ direct circuit. In the acquired orbit grid its membership coefficients have dimension-polynomial height; the transformed energy still retains and charges original input height. The second family need not be a second invertible frame. The proof gives expected polynomial sampling overhead or separately budgeted capped failure, not certain success within a deterministic cap. [Short generator theorem](research-audits/global-unconditional-audit-2026-12-06/SHORT_MODULE_GENERATOR_ACQUISITION.md) and [full-input independent audit](research-audits/global-unconditional-audit-2026-12-06/FULL_INPUT_PAIRED_GENERATORS_INDEPENDENT_AUDIT.md).

These are distinct recorded tradeoffs. This report does not combine the best degree, summand count and coordinate-height claims into an unproved stronger theorem.

### 2.4 Exact image arithmetic and low-order moments

In an independent dual chart the exact source is $\Lambda_D=D\mathbb Z^N$, with energy $y^T D^{-T}GD^{-1}y$. Smith form acquires all its congruences and original-word lifts in polynomial bit work. Its saturation $\mathbb Z^N$ cannot replace it. For the redundant **full** generating frame $A$, an integer left inverse $U$ instead gives the saturated direct-summand image $A\mathbb Z^N=\{y:AUy=y\}$, with exact energy $(Uy)^TG(Uy)$. These two image descriptions concern different charts and are consistent.

The new grid note directly contracts bounded-order mixed moments of the complete ridge polynomial $P$ and dense original energy $E$ on the independent product box. For total order at most $t$, cost is

\[
 [(L+1)(\Delta+1)(N+1)(t+1)]^{O(t+1)}
\]

arithmetic operations, with fixed-polynomial dependence on written coefficient heights and interval endpoint bits. The $O(t+1)$ exponent includes reading and handling the zero-order box. Exact interval power sums avoid scanning numerical interval lengths. Expanding ordered ridge choices and quadratic monomials, or using exact polynomial tensor trains, proves the stated bound. For polynomial $L,\Delta,N$ and polylogarithmic $t$, it is quasipolynomial.

These are **unfiltered product-grid moments**. They are not counts on $P=0$, counts in the original image below a threshold, or a minimum. A low-order filter with sufficient selectivity remains unproved. [Grid image and moment contraction](research-audits/global-unconditional-audit-2026-12-06/GRID_IMAGE_AND_MOMENT_CONTRACTION.md); [independent full-text audit](research-audits/global-unconditional-audit-2026-12-06/GRID_MOMENT_CONTRACTION_INDEPENDENT_AUDIT.md); [full-dual gluing](research-audits/global-unconditional-audit-2026-12-06/SHORT_FULL_DUAL_FRAME_GLUING.md).

### 2.5 Sparse trace indices preserve more exact arithmetic

For a supplied covector and fractional ideal, normalized Gaussian trace measurements admit an exact full-image HNF and inverse-ideal description. Consecutive windows have explicitly determined dyadic and odd-place Smith factors. A stride corresponding to relative trace to a subfield can retain odd component valuations that a long consecutive window misses. In particular the Gaussian-prime-3 relation is visible in the pair of indices $\{0,h/2\}$, even when every consecutive window of at most $h/2$ coordinates has full local image.

After the existing binary-factor multiplier removes normalized dyadic content, a **single $t$-coordinate stride** preserves all component valuations at every odd Gaussian residue norm $q\leq8t$. Any remaining defect is supported where $q\equiv1\pmod{8t}$. Its full multiplier lattice is $J_K^{-1}=J^{-1}\cap K$, acquired without factorization. Exact shortest-covector search in the selected $2t$-dimensional multiplier line costs $2^{O(t^2)}$ times polynomial written-bit work.

This is a positive, factorization-free arithmetic selection rule, including nonprincipal sources. It does not bound the remaining large-prime defect, choose a geometrically useful initial covector, or price the original integer fibers. The $q$ in the cutoff is a Gaussian residue norm; an inert rational prime contributes its square. [Normalized orbit trace image modules](research-audits/global-unconditional-audit-2026-12-06/NORMALIZED_ORBIT_TRACE_IMAGE_MODULES.md).

## 3. Earlier results that remain part of the advance

The latest notes should be read as additions to the root repository, not a replacement for it.

| Earlier result | Established scope and remaining limitation |
|---|---|
| [Marked SVP height compression](MARKED_SVP_HEIGHT_COMPRESSION.md) | Deterministic polynomial-bit preprocessing produces a positive integral marked instance of $O(N^8)$ bits, same field and no larger module rank, with an integral lift preserving all energy orders and ties in the protected ball. It includes nonfree inputs. Therefore a solver quasipolynomial in compressed total input length would give the required fixed-polynomial dependence on original bits. It does not make the numerical minimum polynomial. I read its positivity, marking and ball-preservation proof. |
| [Dyadic graph lift](DYADIC_GRAPH_LIFT.md) | Every fixed-rank integral invariant instance reduces to a free coefficient-metric graph of rank $2r$, same conductor, power-of-two modulus and unit multiplier. Every child minimum decodes to an original minimum. The modulus is bit-bounded in general; a singled-out exponential-prime benchmark admits a polynomial numerical modulus. Graph optimization remains the full problem. I read the module-check acquisition and low-energy gap proof. The local Lean file covers specified identities, not the entire reduction or exact-QP solver. |
| [Primitive paired frames](PRIMITIVE_PAIRED_FRAMES.md) | Already supplies additive-quotient sampling, centered orbit generators, two bounded arrays with exact integral compatibility, polynomial numerical relation coefficients at fixed rank, and input-checkable local-window/stride compilers. A small complete membership transfer yields exact readout even for dense original energy. Uniform interface width is not proved. |
| [Tower panel transfer](TOWER_PANEL_TRANSFER.md) | Prices all branches of a conductor descent under an explicit per-edge distortion/cofactor-discrepancy condition, intersects returned lines with the original source, and controls descendant bit lengths. It also contains prior binary-factor constructions and small-field enumeration. Uniform acquisition of a successful panel or condition remains open. |
| [Packed graph state](PACKED_GRAPH_STATE.md) | Already computes exact graph membership/energy moments with interval power sums at polynomial cost in requested order and written bits, including enormous numerical intervals. A supplied polynomial with a positive selection score gives a priced witness/state readout. Acquiring a successful filter and excluding lower energies are separate obligations. |
| [Invariant search-to-value](INVARIANT_SEARCH_TO_VALUE.md) | Supplies original-vector recovery from a logarithmic number of exact numerical minimum queries in the tower. It reduces the output task but does not answer those queries. This row records the existing scoped theorem; this audit did not recheck its full proof chain. |

There are also substantive completed **recognizable-family** exact algorithms. They are not merely heuristic proposals, but their class hypotheses matter. The [hidden-window manuscript](manuscript/src/dyadic-decoding/hidden-window.tex) recognizes and solves rank-one inputs with a coefficient basis of squared-metric condition number $\kappa<17+12\sqrt2$, and extends to specified quasipolynomial commensurability indices. The [hidden-subfield/odd-factor theorem](manuscript/src/dyadic-decoding/block-descent.tex) starts from the Gram and marking, detects its stated semilinear/subfield structure, and solves exact SVP and arbitrary-target CVP in $2^{O(d)}X^{O(1)}\operatorname{poly}(n,\beta)$; dyadic multiplicities and factors absorbed by the subfield are not separately exponential parameters. I read the main acquisition proofs in these two manuscript files; the linked general subroutines were not all reverified here. The broader [repository audit](REPOSITORY_AUDIT.md) also inventories determinant-cap, near-isometry, Craig, Jacobi and denominator families. Their saved exact results should be retained, with their parameters, rather than advertised as covering arbitrary metrics and ideals.

The historical retrospective certificates placing frozen nonprincipal metrics in a larger recognizable class do not turn the earlier failing frozen selectors into successful implementations of that theorem. This distinction is already made in [REPOSITORY_AUDIT.md](REPOSITORY_AUDIT.md).

## 4. Conditional readout theorems and precise limitations

Several operations are now complete once their stated input structure is acquired. That is meaningful progress, but not global coverage.

* **Small-bag gluing:** Given bags and a junction tree, actual projected image lattices can be acquired and their intersection tested for equality with the full image. Rational linear algebra can test whether bag quadratics sum to the original energy on that image. If both tests pass, min-plus dynamic programming with a nonzero flag gives exact readout in $(2m+1)^{O(b)}$ times polynomial written-bit cost. Negative bag costs are permitted if unjustified partial-cost pruning is avoided. Uniform acquisition of passing polylogarithmic-size bags is not proved. [Short full-dual frame gluing](research-audits/global-unconditional-audit-2026-12-06/SHORT_FULL_DUAL_FRAME_GLUING.md).
* **Small measured images and tensor/value corrections:** Exact image acquisition and high-degree value-module arithmetic on a polylogarithmic measurement space are priced. They must retain joint divisibility and the original integer lift. Continuous projected energy is not the minimum integer-fiber energy. Passing whole-ball integrality equations on an unchanged image cannot alone remove every image point with an expensive integer lift. New measurements can repair particular examples. [Small-measurement processor](research-audits/global-unconditional-audit-2026-12-06/SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md); [projected-fiber analysis](research-audits/global-unconditional-audit-2026-12-06/PROJECTED_FIBER_COST_AND_CONDITIONING.md).
* **Powers and relations:** A certified sharp margin can prescribe a successful power; a short unsuccessful power menu does not prove failure of every power. Conversely, genuine sharp-norm lower bounds can exclude every power of a particular ray or bank without excluding new mixtures, joint value corrections, conditioning or other tensor families. [Quadratic direction audit](research-audits/global-unconditional-audit-2026-12-06/QUADRATIC_POWER_DIRECTION_AUDIT.md).

The new negative statements are correctly scoped. Borsuk–Ulam excludes replacing this odd residual vector by fewer than $N$ real continuous odd outputs while preserving its exact locus; it does not exclude the even scalar SOS, coefficient-norm JL, finite-set sketches or image-aware fiber methods. Mixed-radix coding has small coefficient height but an exponential ordinary polynomial degree when one insists on a full-grid univariate annihilator/digit polynomial; this is not an arithmetic-circuit lower bound. Proper projected images need not determine a fixed dictionary's joint compatibility, but additional orbit readings can repair the explicit example. None is an unconditional impossibility theorem for global exact SVP. [Finite-grid/sketch proof](research-audits/global-unconditional-audit-2026-12-06/FINITE_GRID_RADICALITY_AND_SKETCH_READOUT.md); [gluing counterexample and repair](research-audits/global-unconditional-audit-2026-12-06/SHORT_FULL_DUAL_FRAME_GLUING.md).

## 5. Saved verified practical evidence

### Degree 32: exact squared minimum 8

The completed [nearest-neighbor transfer](research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/README.md) solves `perturbed_nonprincipal_degree32`. The stored [independent result](../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/independent_results.json) records `PASS`, complete schedule, `EXACT`, and lower and upper both 8. The winning original-coordinate word in context 49 is

```text
(-30,-35,-16,-11,-39,-45,-19,-40,-9,-24,-24,-37,-9,-12,-40,-40,
 -9,-11,-21,-23,-5,-5,-12,-8,-38,-42,-17,-17,-33,-50,-10,-43).
```

The authorized run checked its energy in the original Gram and its membership through the rational embedding. This audit copied the saved word and result; it did not reevaluate the word. [Original readout](../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/readout.json), [winning context](../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/context_0049.json).

The proof uses the metric identity checked in the saved run

\[
 q'(x)=3\sum_i x_i^2+2\sum_{i=1}^{31}x_ix_{i-1}-2x_0x_{31}
       \geq\sum_i x_i^2.
\]

An original incumbent of energy 9 makes the physical box $[-3,3]^{32}$ complete. Exact intersection arithmetic supplies the index-193 syndrome; the quotient marking has multiplier 154, three nonzero length-64 orbits, and the zero class. The transfer handles all orbit representatives and first digits, retains a nonzero flag, and includes the negative closing edge. It does not prune by partial energy. Bellman inequalities plus attained predecessors and exact closure prove optimality of every table; the independent checker is a certificate traversal, not a second optimizer. [Transfer proof](research-audits/global-unconditional-audit-2026-12-06/NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md), [protocol](research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/PROTOCOL.md).

| Saved evidence | Value |
|---|---:|
| Complete contexts, including controls | 64 |
| Main input contexts | 25 |
| Independently checked transitions | 5,193,757 |
| Stored cells | 1,957,812 |
| Predecessor attainments | 854,954 |
| Table payload bytes | 23,493,744 |
| Controls | 3, each exact minimum 3 |
| Independently enumerated control words | 4,851 |
| Rejected corruptions | 4 |
| New outer run, compilation/checking/cleanup included | 6.582698834129 s |
| Separate constructor/seal envelope | 0.369979041861 s |

The corruptions concern a wrong syndrome, an omitted orbit, a changed nonwinning signed wrap, and accepting zero. A wholly unreachable context was completed correctly. There was no process failure, timeout or retry; timeout/interruption/budget branches were not exercised. The saved post-review checked 138 sealed hashes and final bindings. That hash audit was not repeated here. [Independent review](research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/INDEPENDENT_REVIEW.md), [binding summary](../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/POST_RUN_SUMMARY.json), [outer process](../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/outer_process.json).

The disjoint new seal-plus-run total is about 6.952678 seconds. This is **not a cold acquisition total**. The prior canonical-embedding run took 1.948141916 seconds for its eight-case panel, including its fixture phase; the main original child had its separately recorded 1.762358750-second acquisition envelope. Later unsuccessful runs remain charged separately. Nested producer/checker/core times must not be added to outer time again. The reusable transfer costs $O(CnpA^3)$ in its stated parameters, including the **numerical** quotient index $p$ and alphabet $A$; neither an arbitrary-input canonical embedding nor a globally small quotient/interaction width is supplied.

### Degree 8: exact squared minimum 7

The saved [power-256 continuation](research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/README.md) solves `unresolved_unary_degree8`, with original word $(1,0,0,0,0,0,0,0)$. A sharp-margin proof selected power 256 of the already acquired row $f=(1+w+w^2)xy$ **before** execution. The exact saved rational score is approximately 0.00584575579916479, strictly below the proved $85/99<1$. Its numerator/denominator have 5,929/5,937 bits; floating-point approximation is not the acceptance test.

The relation forces all through-energy-6 words onto the two axes. The saved run freshly saturated both axes in the original lattice. Each child has an exact lower bound 7 and an attaining word, and the original marking pairs the children. The independent checker contracts 257 monomials in a diagonal Hermitian metric instead of replaying the producer's 255-step recurrence. Three controls passed and three corruptions were rejected. No new LLL or original-lattice/child-tree enumeration was used. [Exact kernel](../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/kernel.json), [result](../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/results.json), [independent result](../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/independent_results.json), [independent review](research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/INDEPENDENT_REVIEW.md).

New outer time was **1.203259333 seconds**, including producer and independent checker. Earlier acquisition at 35.210821750 seconds and the 13.054707291-second powers-2/4/8 continuation are separate inherited work. This is a proved input-specific successful continuation, not a uniform successful-direction supplier or uniform useful-power bound.

### Earlier unsuccessful outcomes remain unchanged

| Frozen operation | Historical outcome to retain |
|---|---|
| [Trace-square acquisition](research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/README.md) | All 40 returned main rows fail; degree eight UNKNOWN 6–7 and degree 32 UNKNOWN 3–9. The degree-32 LLL output was valid partial output after a soft limit, not a fully reduced basis. |
| [Powers 2, 4, 8](research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/README.md) | All 120 main tests fail; same UNKNOWN intervals; no main child. Outer time 13.054707291 s. |
| [Native sharp-gate preflight](research-audits/global-unconditional-audit-2026-12-06/INTRINSIC_TRACE_BANK_DETERMINANT_PREFLIGHT.md) | Withdrawn before execution by a complete-bank lower bound. This is an analytic refusal, not a failed or successful run. |
| [Index-four orbit products](research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/README.md) | 36 offers deduplicate to four exact sharp refusals; software UNKNOWN 3–9, with the separate analytic bound 7–9; no main child. Outer time 3.791010375 s. |

The later exact answers supersede uncertainty about the named mathematical inputs; they do not rewrite the outputs or costs of those earlier algorithms. In particular unsuccessful finite-power tests cannot be turned into an all-powers impossibility claim. The degree-32 transfer also shows why retaining the original coupled metric matters: the separately recorded metric/provenance argument places its minimizing physical words in canonical energy four, while canonical minimum-three words cannot attain the perturbed minimum eight. [Perturbed metric provenance](research-audits/global-unconditional-audit-2026-12-06/PERTURBED_UNARY_METRIC_BASE_PROVENANCE.md).

## 6. Provenance and overclaim corrections

The main recent proofs survive source-level audit with their explicit scopes. The following distinctions should remain in any presentation of the results.

1. **The new global achievement is membership-certificate acquisition.** Successful certificate coverage is proved for this specific interval construction. It is no longer accurate to describe *every* route as missing any globally acquired successful equation or any finite exact locus. What remains here is least-energy nonzero extraction.
2. **Few orbit generators and exact paired compatibility are prior work.** [PRIMITIVE_PAIRED_FRAMES.md](PRIMITIVE_PAIRED_FRAMES.md) already has the core sampling/centering operation and stronger selected-interface constructions. The new contribution is a direct ordered-minima full-input composition, rank-independent success bound, coefficient-height control and compact interval-circuit consequence. It removes particular preprocessing prerequisites for that output.
3. **Moment contraction has prior work.** [PACKED_GRAPH_STATE.md](PACKED_GRAPH_STATE.md) already supplies exact interval moments after graph reduction. The new note gives a direct acquired dual-grid interface retaining the dense original metric. The corrected $O(t+1)$ accounting covers zero order; it changes no filtered-count or optimization claim.
4. **Binary normalization and small-field searches have prior work.** The trace-image note correctly credits [TOWER_PANEL_TRANSFER.md](TOWER_PANEL_TRANSFER.md) and [DYADIC_PROJECTIVE_CONTENT.md](DYADIC_PROJECTIVE_CONTENT.md). Its useful new arithmetic conclusion is the exact trace-image/stride analysis and simultaneous small-residue cutoff, with geometry still separate.
5. **Height and freeness were already reduced away as formulations.** [MARKED_SVP_HEIGHT_COMPRESSION.md](MARKED_SVP_HEIGHT_COMPRESSION.md) and [DYADIC_GRAPH_LIFT.md](DYADIC_GRAPH_LIFT.md) remain central; neither numerical degree nor original integrality can be dropped after invoking them.
6. **Proof, implementation and formalization are distinct.** The interval SOS is analytically constructed; the successful transfer solves the corresponding box and syndrome directly. The practical experiments are classical. Historical Lean checks certify their stated scopes, not every new Markdown theorem or global exact SVP.
7. **Versioned wording must be read in order.** Some sealed theorem/protocol openings retain proposal-stage wording, while later authorization, completion and independent-review records document the single completed run. Earlier READMEs can accurately report an old UNKNOWN result even after a separate method solves the same input. No frozen text should be rewritten to erase this history.

## 7. The precise remaining theorem

For the newly acquired certificate, the remaining task can be stated without an unspecified frame oracle:

> Starting only from an arbitrary admissible $(G,J)$, acquire the certified incumbent, full-dual frame and exact finite image described above, then return one nonzero original integer word of least quadratic energy in total $\exp((\log n)^{O(1)})\operatorname{poly}(\beta)$ work, uniformly in the specified rank range, with a fixed original-bit exponent and all failed work included.

The frame is acquired; its widths and numerical polynomial degree are bounded; original membership is exact; radicality, rational splitting and scalar-orbit symmetry are established; low-order unfiltered moments are affordable. The missing theorem must still control global compatibility and selection—through a uniformly acquired small-state decomposition, successful bounded-order filter, minimum-preserving descent, bounded search, or another proved procedure. It must price integer fibers, joint arithmetic, dense energy, unsuccessful branches and original-coordinate output. A compact representation alone supplies none of those cost bounds.

The repository has therefore advanced from several supplied-data tensor and decoder interfaces to a **global, exact, compact membership representation**, and from two saved UNKNOWN inputs to two independently certified exact answers. It has not established the requested unconditional practical quasipolynomial quantum exact-SVP algorithm. This conclusion follows from the substantive proof endpoints and saved run scopes inspected above, not merely from the status sentences in an index.
