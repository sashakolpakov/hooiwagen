# Independent results audit — 7 December 2026, 19:37 Toronto

**Result cutoff: 2026-12-08 00:37:30 UTC / 2026-12-07 19:37:30 America/Toronto.**
This new, unsealed side-agent report preserves the [12:20 snapshot](AS_OF_RESULTS_AUDIT_2026_12_07_1220_ET.md). It assesses saved working-tree results through the stated cutoff; subsequent review of this report is editorial finalization.

**The requested global exact-SVP theorem remains unproved.** The source paper supplies quasipolynomial quantum approximation, norm-one and structural algorithms. The repository now supplies globally acquired exact membership representations, constructive local image certificates, and exact joint processors with explicit complexity parameters. It has not bounded those joint-processing parameters uniformly for arbitrary inputs.

The latest practical answers remain **squared minimum 8 in degree 32** and **squared minimum 7 in degree 8** on the two named frozen inputs. The new work since the earlier snapshot is analytic; it adds no execution, benchmark, practical quantum implementation, or new empirical success.

## 1. Scope, evidence and imported theorems

The objective is exact shortest-vector search from positive integral marked data $(G,J)$, where $J^n=-I$, $n$ is dyadic, and ordinary dimension is $D=rn$. It includes nonfree modules, arbitrary invariant metrics and original-coordinate output. For fixed or polylogarithmic module rank, the target cost is $\exp((\log n)^{O(1)})\beta^{O(1)}$ with a **fixed** original-bit exponent and all acquisition, unsuccessful trials and readout charged.

This audit draws on substantive source-text reviews across the continuation, including complete saved-text reviews of the physical and affine compilers, projected-image construction, frame normalization and several readout notes. The newest index claims were checked against their proof endpoints. The fixed-cap audit read the original root notes and relevant primary sources. Saved experiment JSON and reviews were inspected as records.

**No mathematical program was executed or imported:** no producer, checker, verifier, experiment, historical replay, compilation or Lean build. No frozen artifact or protocol was modified. “Saved verified” means the stored authorized run and independent check report verification; this report does not claim a fresh numerical traversal or hash audit. It is not a line-by-line re-verification of every repository theorem or upstream dependency.

The source paper corresponding to the user's earlier title is *Galactic quasi-polynomial quantum algorithms for integral and module lattices*, in the pinned [local PDF](research_sources/formal-math/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf). The source package is pinned at commit 487d55985d80f85f6b749248c513ec43eae38336.

Theorem B(b) supplies ordered independent words with
\[
 \|y_j\|\le\Phi_D\,\operatorname{nd}_j(L)\le\Phi_D\lambda_j(L),
 \qquad \Phi_D=(\sqrt D+7)^2/(2\pi)<11D.
\]
Its time dependence is quasipolynomial for fixed or polylogarithmic $r$, with a fixed polynomial original-bit factor. Its zero-error interface permits correct output or explicit failure; bounded repetitions and repeat-until-success have different guarantees. It does not say the words generate the full integer lattice or attain its minimum. [Formal B(a)/B(b) statements](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean); [dual-input scope audit](research-audits/global-unconditional-audit-2026-12-06/PAPER_BB_DUAL_PREPROCESSING_SCOPE_AUDIT.md).

The exact norm-one theorem works on arbitrary integral ordinary Grams. Marked isometry and orthogonal-decomposition algorithms provide further genuine structural tools. None is an arbitrary-energy exact-SVP algorithm. B(a)'s determinant-scale radius and B(d)'s sampling width must retain their stated parameter costs. [Cases.lean](research_sources/formal-math/lattices/PaperDefs/P01/Cases.lean); [PartFive.lean](research_sources/formal-math/lattices/PaperDefs/P01/PartFive.lean); [published boundary](PUBLISHED_BOUNDARY.md).

The historical [published audit](../references/published_audit.json) records 248 theorem checks and explicitly records that universal worst-case exact SVP and an independent Comparator/nanoda replay were not verified. The recorded 8,175-job Lean build is historical. New Markdown compositions are not automatically formalized by those checks.

## 2. Unconditional general-input acquisition and representation

**Height is already reduced at bit cost.** [Marked height compression](MARKED_SVP_HEIGHT_COMPRESSION.md) gives an integral marked instance of $O(D^8)$ written bits, no larger module rank, and an integral original-word lift. Its protected ball preserves all energy orders and ties, including the complete shortest shell. It does not bound the numerical minimum polynomially. This result is essential whenever a processor raises its entire circuit size to a growing exponent.

**Freeness is already reduced as a formulation.** The [dyadic graph lift](DYADIC_GRAPH_LIFT.md) converts arbitrary fixed-rank input to a free coefficient-metric graph of rank $2r$, retaining exact minimum decoding. Its numerical modulus and energy cap may be enormous. Graph optimization still contains the original task; a free graph is not automatically a free unary instance.

**A complete short dual frame is acquired.** Primal and dual B(b) calls give an incumbent $\mu\le B\le(11D)^2\mu$ and independent short integral dual rows. Rounding or nearest-plane completion adds residual rows with an exact identity $I=KA+R$, proving full dual generation without enumerating the frame index. [Global membership certificate](research-audits/global-unconditional-audit-2026-12-06/GLOBAL_BOUNDED_DEGREE_MEMBERSHIP_CERTIFICATE.md).

The separate [short module-generator acquisition](research-audits/global-unconditional-audit-2026-12-06/SHORT_MODULE_GENERATOR_ACQUISITION.md) obtains at most $2r$ seeds whose signed rotations generate the full dual, with normalized widths at most $121D^4$. It includes nonfree inputs. Quotient sampling, centering and two orbit families have direct prior credit in [primitive paired frames](PRIMITIVE_PAIRED_FRAMES.md); the later composition removes particular preparation prerequisites and prices acceptance and coefficient heights.

**Exact finite membership is not merely a promised certificate.** Products of consecutive affine factors give integer-valued interval polynomials; a sum of their squares vanishes exactly on the original lattice inside the incumbent ellipsoid. Orbit summation preserves $J$-invariance. Retaining independent unpowered interval equations gives a finite ideal radical and split over $\mathbb Q$. Its rational grid can still contain exponentially many points.

The latest [nearest-plane/common-width refinement](research-audits/global-unconditional-audit-2026-12-06/ADAPTIVE_INTERVAL_FRAME_DEGREE.md) uses
\[
 m=\left\lceil121D^3\max(1,\sqrt D/2)\right\rceil .
\]
The unpowered invariant SOS has cap supremum below $1/64$, degree $4m+2=O(D^{7/2})$, and a direct orbit circuit of $O(D^{11/2})$ operations. This sharpens the earlier degree-$O(D^4)$ bound and removes the intermediate logarithmic power. It does not perform minimum selection.

[Exact grid-moment contraction](research-audits/global-unconditional-audit-2026-12-06/GRID_IMAGE_AND_MOMENT_CONTRACTION.md) prices pinned unfiltered moments on the acquired independent product grid. Low-order moments and radicality do not themselves evaluate the membership-zero indicator or an energy threshold. [Packed graph state](PACKED_GRAPH_STATE.md) already prices exact interval moments polynomially in numerical order; a limitation at polylogarithmic generic moment order must not be misreported as excluding that stronger interface.

## 3. New constructive projected-image certificates

[Exact projected-image certificates](research-audits/global-unconditional-audit-2026-12-06/EXACT_PROJECTED_IMAGE_CERTIFICATES.md) complete certificate acquisition on every supplied short integral measurement space, including the general real/conjugated interface.

For full-row-rank integral $P\in\mathbb Z^{d\times D}$, set
\[
 \Lambda=P\mathbb Z^D,\quad K=PG^{-1}P^T,\quad
 E_B=\{y:y^TK^{-1}y\le B\},\quad W=\sqrt B\,R,\quad R^2\ge\max_iK_{ii}.
\]
HNF acquires $\Lambda^\vee$. Reduce its basis rows modulo $\mathbb Z^d$ by nearest-plane in metric $K$; the standard rows and the residuals generate the entire dual, with residual squared norms at most $dR^2/4$. Preprocessing has polynomial written-bit cost.

The resulting integer-valued SOS has degree $O(\sqrt d\max(1,W))$, supremum below $1/64$ on $E_B$, and zeros there exactly $\Lambda\cap E_B$. Standard coordinate interval equations together with the SOS give a split radical finite presentation. Optional complete value-gcd normalization is priced separately; value one is not assumed for the redundant generating frame.

All polylogarithmic subsets of the acquired short frame, and their exact finite image tables, have quasipolynomial total cost. Written affine sections also work: complete the square, use the smaller projected covariance, and shift each dual reading by a nearest integer. The extra radius is at most $1/2$; a large origin affects written bits, not numerical width. No uniform bound on arbitrary recursively produced section heights is asserted.

The unresolved quantity is the integer-fiber price
\[
 \psi(y)=\min\{x^TGx:x\in\mathbb Z^D,\ Px=y\}.
\]
The real Schur value $y^TK^{-1}y$ can be smaller. Even exact marginal prices cannot simply be added: for $q=x_1^2+x_2^2$ and $P_\pm=x_1\pm x_2$, the word $(1,0)$ has energy one but $\psi_+(1)+\psi_-(1)=2$. Existing [full-image gluing](research-audits/global-unconditional-audit-2026-12-06/SHORT_FULL_DUAL_FRAME_GLUING.md) correctly requires compatible original fibers and an actual energy decomposition.

## 4. Exact joint readout with acquired, measurable parameters

The [physical-variable acceptance compiler](research-audits/global-unconditional-audit-2026-12-06/PHYSICAL_VARIABLE_ACCEPTANCE_COMPILER.md) starts from the actual Boolean verifier, not a supplied acceptance tensor. It conditions on physical variables shared at multiplication gates and memoizes gate/restriction states. If $\kappa_{\rm phys}$ bounds their accumulated support along a path, compilation costs $s(N+2)^{O(\kappa_{\rm phys}+1)}$.

Its multilinear output gives exact prefix counts by modular evaluation at half coordinates. Threshold bits are external integer parameters, so their original-height dependence is not raised to $\kappa_{\rm phys}$. On the short-frame grid, $N=O(D\log D)$. Direct validation of the integral invertible frame, original incumbent and rational row-width inequalities certifies complete cap coverage. Source failure and overflow are explicit; returned minima after completed exact readout are sound.

The newer [affine-interface support solver](research-audits/global-unconditional-audit-2026-12-06/AFFINE_INTERFACE_SUPPORT_READOUT.md) works on arbitrary affine-literal AND/OR DAGs. At an AND it retains the whole context $U$ and conditions on
\[
 U'=(W_{\rm left}+U)\cap(W_{\rm right}+U).
\]
The two remaining feature spaces are independent modulo $U'$, so feasible child features glue by binary linear algebra. OR alternatives may overlap. It computes the exact **binary** affine hull together with at most $N+1$ actual satisfying witnesses; it does not substitute hull points for valid assignments or count models.

Each strict context increase raises dimension. With maximum dimension $\kappa_{\rm aff}$, at most $\sum_{j\le\kappa_{\rm aff}}s^j$ rowspaces occur, determined by strict-update gate sequences. The deterministic total bound is $(s+2)^{O(\kappa_{\rm aff}+1)}\operatorname{poly}(N)$, including capped unsuccessful discovery. OVERFLOW certifies only a budget violation for this representation.

Height compression followed by ordinary exact LLL supplies a complete two's-complement box with $N=O(D^2)$ physical bits in an actual unimodular lattice basis. Its energy-only verifier has no image, range or nonzero predicate. An actual returned witness distinct from zero decides a positive threshold. All written verifier data are polynomial in $D$ before the $s$-dependent exponent, giving total
\[
 \operatorname{poly}(D,\beta)+(D+2)^{O(\kappa_{\rm aff}+1)}.
\]
Completed queries also yield every parity equation valid on the cap and its marking-stable finite-index preimage. These are acquired consequences, not guaranteed dimension drops.

The parameter can genuinely improve on physical overlap: independent dense parity pairs have physical overlap $N$ but $\kappa_{\rm aff}=0$, despite exponentially many solutions. Conversely a simultaneous invertible $\mathbb F_2$ rebasing of the **same DAG** preserves $\kappa_{\rm aff}$. Integer basis or digit changes with carries are different operations.

These are exact algorithmic theorems with measured costs. **Neither $\kappa_{\rm phys}$ nor $\kappa_{\rm aff}$ has a uniform polylogarithmic bound for arbitrary marked input.** Prior rowspace gluing and witness bases are credited to [affine separator recovery](AFFINE_SEPARATOR_RECOVERY.md), [affine exception joins](AFFINE_EXCEPTION_JOIN.md), and [weighted feature windows](WEIGHTED_FEATURE_WINDOWS.md). Affine envelopes and knowledge compilation are established external ideas; the new contribution is the explicit acquisition/cost composition.

## 5. Tensor, chart and renewal advances retain their scope

| Operation | Proved advance; outstanding global obligation |
|---|---|
| [Primal-frame normalization](research-audits/global-unconditional-audit-2026-12-06/PRIMAL_FRAME_TENSOR_NORMALIZATION.md) | Full primal and dual orbit indices are at most $(11D)^D D^{D/2}$. Transition determinants and capped Cramer numerators have norm at most $(121D^3)^D$. A public prime $p\equiv3\bmod8$ of size $D^{O(r)}$ makes relative coordinates well-defined and nonzero coordinates units. This removes arbitrary dual-frame encoding, not dependence on the acquired primal anchors. |
| [Modular power readout](research-audits/global-unconditional-audit-2026-12-06/ORIGINAL_FRAME_MODULAR_POWER_READOUT.md) | Common-pivot tags for $e=2^h$, with $h$ in binary, have at most $4n^2$ verified preimages in bounded original readings. Cost avoids numerical $e$. The tags or a covering modular family must still be acquired. |
| [All-prime toric compiler](research-audits/global-unconditional-audit-2026-12-06/TORIC_CHART_ALL_PRIME_READOUT.md) | Every integer point in the affine closure of a supplied scalar monomial family survives every prime in a list of cost $(1+Np)^{O(q)}\operatorname{poly}(\beta)$, where $q$ is scalar exponent rank. Handles poles, compact constants and zero boundary coordinates. It does not acquire a minimum-containing family uniformly. |
| [All-prime tensor readout](research-audits/global-unconditional-audit-2026-12-06/ALL_PRIME_TENSOR_RANK_READOUT.md) | Enumerates finite-field tensor-train cores; final integral minors preserve rank despite factor poles or cancellation. The entire power/order/pivot schedule is priced. A minimum satisfying one of the scheduled rank bounds is not guaranteed. |
| [Circuit prefix-rank readout](research-audits/global-unconditional-audit-2026-12-06/CIRCUIT_PREFIX_RANK_READOUT.md) | Modular identity tests replace monomial expansion for supplied compact charts, including exponential formal degree. Final formal rank controls prefix ranks. Output checks and overflow are sound; coverage has explicit Monte Carlo error. Rank modulo an unknown image/energy ideal is not obtained for free. |
| [Lacunary parameter readout](research-audits/global-unconditional-audit-2026-12-06/LACUNARY_PARAMETER_READOUT.md) | Sparse low-degree factoring prices repeated algebraic parameters with huge binary exponents, and pinned multivariate finite algebras. Parameter count, algebraic degree, labels and acquisition remain charged. |
| [Signed multiplier compression](research-audits/global-unconditional-audit-2026-12-06/SIGNED_MULTIPLIER_IDEAL_COMPRESSION.md) | Arbitrary signed repetitions and overlapping prime supports are priced by ideal rank and the acquired unit subgroup modulo circular units; compact reconstruction avoids huge intermediate powers. No uniform bound on this price or on multiplicative coverage follows from short additive generators. |

There is already **global constructive coverage** in [relevant-vector closure](RELEVANT_AGREEMENT_CLOSURE.md): an acquired pool reaches a minimum with at most $2^{O(r)}(16D)^{4r}D^{O(1)}$ successful relevant gates. It is inaccurate to call this merely a conjectural covering family. The unresolved cost is finding/evaluating the successful history.

The [explicit-rank history processors](AGREEMENT_DERIVATIONS.md) cost $D^{O(r(t+1)^2)}\operatorname{poly}(\beta)$ for $t$ total operations, or $D^{O(k^3+rk^2+r+1)}\operatorname{poly}(\beta)$ for history-wide degree-four-field span dimension $k$, with starting-menu factors separately charged. Polynomial gate existence does not give polylogarithmic $t$ or $k$; the latter is not the original module rank or endpoint span.

[Deterministic sparse-window catalogues](research-audits/global-unconditional-audit-2026-12-06/DETERMINISTIC_SPARSE_WINDOW_CATALOGUE.md) supply coherent local receivers for every capped word, including nonunit saturation indices. [Saturation-index stabilization](research-audits/global-unconditional-audit-2026-12-06/SATURATION_INDEX_STABILIZATION.md) achieves all prescribed polylog-window index bounds with a dimension-only quasipolynomial update budget. These are positive local acquisitions, but local stationarity and complete local descriptions do not yet imply a global minimum or a cheap join.

Full-support products, sparse recursive tensors and alternative variable orders remain available. Existing counterexamples often have explicit compact repairs. A low-rank residual is not its zero indicator; an existential rank-one delta at an unknown optimum is not an acquired acceptance tensor. [Sparse-leaf comparison](research-audits/global-unconditional-audit-2026-12-06/SPARSE_LEAF_TENSOR_FIRST_SHELL.md); [orbit-local energy audit](research-audits/global-unconditional-audit-2026-12-06/ORBIT_CLOSED_LOCAL_ENERGY_JOIN_LIMIT.md).

## 6. Fixed-cap landscape and the exact norm-six gap

Here $k$ denotes a **numerical** squared-energy cap, not its bit length.

| Class | Established exact capability |
|---|---|
| Arbitrary integral ordinary lattice, cap one | Published quantum QP complete norm-one listing. |
| Arbitrary integral marked module, caps one/two | [Reflective vectors](REFLECTIVE_VECTORS.md) lists all primitive reflectors, hence both shells, in QP at fixed/polylog rank; explicit group enumeration costs $D^{O(r^3)}$. |
| Arbitrary unary integral input, cap two | [Small-energy theorem](SMALL_ENERGY.md) gives deterministic polynomial decision/search, including nonfree inputs and negative answers. |
| Every free unary input, fixed cap $k$ | [Short Galois class relations](SHORT_GALOIS_CLASS_RELATIONS.md) already gives deterministic classical polynomial complete-ball listing, without a supplied free generator. This is prior, not a new discovery of this audit. |
| Free unary input, polylog cap | [Fourier square recovery](FOURIER_SQUARE_RECOVERY.md) gives complete listing in $2^{O(k^2\log^2(2n))}\operatorname{poly}(\beta)$. |
| Arbitrary nonfree unary input, fixed cap $k>2$ | General profile/allocation enumeration gives $\exp(O_k(n/\log n))\operatorname{poly}(\beta)$; additional Galois, index and descent conditions solve stronger families, but no general QP bound follows. [Refreshed allocation audit](research-audits/global-unconditional-audit-2026-12-06/UNARY_PROFILE_ALLOCATION_BOUND.md). |

At every module rank, [Cohen/Sanders sparsity](research-audits/global-unconditional-audit-2026-12-06/COHEN_SPARSE_POSITIVE_PROFILES.md) yields a complete polynomial-size profile bank at fixed $k$, with a very large $k$-dependent exponent. The primary [Sanders theorem](https://arxiv.org/pdf/1610.07092) bounds the Fourier-algebra decomposition; half-turn antisymmetry gives the dyadic sparsity consequence. It does not solve profile representation.

For unary $(I,\alpha)$ and profile $h$, recovery requires an integral cofactor $A$ with $A\bar A=(h)/(\alpha I\bar I)$. Only **after choosing it** does the norm-compatible [Lenstra–Silverberg Theorem 1.3](https://arxiv.org/html/1706.07373v3) give deterministic polynomial generator recovery. The older Galois-relation theorem already acquires bounded homogeneous allocation relations; the input-dependent inhomogeneous translate remains substantive.

[Bounded-minimum decision reduction](BOUNDED_MINIMUM_FREE_EVEN_DECISION.md) reduces every unary cap-three input to the bit “is there a squared-norm-six word?” on **free even unimodular, well-rounded rank-two** inputs, with the first two nonconstant theta coefficients zero. The cutoff is fixed on positive and negative queries, and target dimension is $O(n)$ with a substantial absolute constant. The bit evaluator is not supplied.

Rank-two freeness does not invoke the unary square decoder. [Hermitian isotropic covers](HERMITIAN_PROFILE_ISOTROPIC_COVER.md) make $H/h$ integral on acquired preimages and then use norm-one listing. At constant $h=6$, a split local component can require exactly $3^{n/2}+1$ totally isotropic submodules for a complete local cover. This does not exclude a globally informed compact selection.

[Centered dual shell recovery](CENTERED_DUAL_SHELL_RECOVERY.md) already reconstructs every fixed-cap ball using polynomially many degree-at-most-$4k+1$ moments, **given** dual Gaussian samples at squared width $O_k(\log D)$. Decision needs only a scalar mean:
\[
 \frac{Ds^2/(2\pi)-\mathbb E q(Y)}{s^4}
 =u\,Z'(u)/Z(u),\qquad u=e^{-\pi s^2}.
\]
Inverse-polynomial accuracy suffices at fixed $k$. Published general sampling guarantees squared width $\Omega(D)$ at fixed minimum, giving exponentially small shell signal. Input-only sampling or mean evaluation at the narrower width remains unproved. Polynomial moment dimension is already available.

The new [rotational shell-kernel audit](research-audits/global-unconditional-audit-2026-12-06/ROTATIONAL_SHELL_KERNEL_LIMIT.md) tests one proposed tensor repair. The cardinal polynomial $P_k(t)=t\prod_{j=1}^{k-1}(t^2-j^2)/(2k-1)!$ is identity on signed shell representatives but fails positive definiteness on actual source words. Any full-$O(D)$-invariant PSD polynomial kernel vanishing at the necessary angle $1/2$ needs a harmonic block of degree at least $1+D/16$ and exponential explicit feature rank. The result excludes neither input-dependent/$J$-equivariant corrections nor implicit large-rank contractions or separately decoded collisions.

## 7. Saved practical evidence: unchanged since the earlier snapshot

| Frozen operation | Saved result and measured new cost |
|---|---|
| [Unary nearest-neighbor transfer](research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/README.md) | Degree 32, perturbed nonprincipal input: **EXACT 8**, original word retained in [readout](../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/readout.json), winning context 49. Outer time 6.582698834129 s; separate seal envelope 0.369979041861 s. |
| [Unary certified power 256](research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/README.md) | Degree 8: **EXACT 7**, original witness $e_0$. Outer time 1.203259333 s. The power was prescribed before execution by a sharp-margin argument. |

The transfer's complete $[-3,3]^{32}$ box follows from the saved identity $q'\ge\|\cdot\|_2^2$ and incumbent nine. The index-193 quotient, multiplier 154, all syndrome orbits, signed wrap and nonzero flag are included. Across controls and main input, 64 contexts, 5,193,757 transition inequalities, 1,957,812 cells and 854,954 predecessor attainments were checked; three controls passed and four corruptions were rejected. [Saved independent result](../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/run/independent_results.json); [binding/timing summary](../code/research-audits/global-unconditional-audit-2026-12-06/unary-nearest-neighbor-transfer/POST_RUN_SUMMARY.json).

The power run's exact rational score is about 0.00584575579916479, below $85/99$; axes were saturated and both child minima certified as seven. Its independent checker uses a 257-monomial diagonal contraction rather than replaying the 255-step producer recurrence. Three controls passed and three corruptions were rejected. [Saved independent result](../code/research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/run/independent_results.json); [independent review](research-audits/global-unconditional-audit-2026-12-06/unary-certified-power256/INDEPENDENT_REVIEW.md).

Neither outer time is a cold acquisition total. Earlier acquisition, unsuccessful continuations and sealing remain separately charged; nested producer/checker times must not be added again. The transfer's general cost depends on the numerical quotient index and alphabet. The power run supplies no uniform successful-direction or useful-power theorem. No timeout or retry branch was exercised in these completed runs.

Historical failures remain: [trace-square acquisition](research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/README.md) had all 40 main rows fail; [powers 2/4/8](research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/README.md) had all 120 main tests fail; [index-four orbit products](research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/README.md) had four exact refusals after deduplication. The native sharp-gate proposal was withdrawn analytically before execution. Later exact answers do not rewrite these outputs or costs.

## 8. Overall finding and precise remaining bound

The substantial unconditional advance is now broader than membership alone: globally acquired membership, exact local image certificates, coherent all-cap local receivers, and two direct exact joint processors with proved measurable costs are available. The newest local SOS and affine support proofs close specific acquisition gaps. Recognizable families and fixed examples remain genuine successes with their hypotheses retained.

Prior credit is essential: [primitive paired frames](PRIMITIVE_PAIRED_FRAMES.md), [tower panel transfer](TOWER_PANEL_TRANSFER.md), [packed graph state](PACKED_GRAPH_STATE.md), height compression, graph lifting, Galois class relations and the earlier rowspace joins already supplied many underlying operations. New composition and sharper accounting must not be presented as first discovery of those mechanisms.

For the affine route, the missing sufficient theorem is an input-only, fully priced construction or correction of an equivalent minimum-preserving verifier whose acquired full-context dimension is polylogarithmic after height compression. Alternatively, one can bound a different exact tensor/filter computation or prove a uniformly affordable minimum-reaching descent. Existence of a small representation after knowing the answer is insufficient.

For the closure route, global coverage is already proved; what is missing is a quasipolynomial search/evaluation bound for at least one successful history, or a compact full-support computation handling longer histories. For the projected route, membership tables are acquired; original integer-fiber energy and an affordable exact global join still require proof.

The audit therefore does **not** certify the requested unconditional practical quasipolynomial quantum exact-SVP algorithm. It certifies the narrower progress and boundaries stated above at the source-text level. This refreshed audit is complete as a report; the global research objective remains active.
