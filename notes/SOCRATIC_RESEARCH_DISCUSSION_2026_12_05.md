# Acquisition: what this discussion established

This record reconciles the latest discussion with the existing repository. The published manuscript release and the frozen acquisition experiment are unchanged. The calculations below certify constructed examples; they are not a fresh success-rate experiment on hidden inputs.

The subsequent discussion produced stronger reversible-code, arbitrary binary-hull and reflection-acquisition results. Their strongest current statements, prior-art corrections and practical scope are consolidated in [the decoding and acquisition assessment](REVERSIBLE_DECODING_ASSESSMENT.md). The earlier arguments and their limits remain below.

## Does the new projector argument improve the solvable range?

It gives a smaller auxiliary problem and a useful structural explanation. The same recovery range already follows from the repository's binary forms and unary norm completion.

Let a marked rank-two module over a degree-\(n\) dyadic field contain an unknown orthonormal coefficient frame \(E\), of index \(T\). With fixed slack in \(T^{1/n}<\sqrt2\), the input Gram and scalar action suffice to recover its two field lines and list all compatible frames in bounded-error quantum quasipolynomial time. The lines are unique throughout this range; the phases on them need not be. At \(T=2^{n/2}\), the module

\[
 E+R(e_1+e_2)/(1+i)
\]

contains both the original frame and a Hadamard frame with different lines. Thus the worst-case line-identification threshold is sharp. This is an identifiability threshold, not a hardness threshold or a limit on special instances.

The new proof decodes trace-one projectors in a rank-three auxiliary module. Its determinant estimate is

\[
 \operatorname{nd}_{\min}\bigl((M\otimes_R\bar M)_{\operatorname{tr}=0}\bigr)
 \ge T^{-1/n}.
\]

It uses Bost–Chen tensor semistability in the semistable case and a quotient of the two-step slope filtration otherwise. The earlier binary-form first stage already covers every vector of squared length at most one when \(T^{1/n}\le c<\sqrt e\). Degree 11, hence auxiliary rank 12, suffices throughout the smaller \(\sqrt2\) range. Existing unary completion then supplies the frames. The new rank-three construction is an alternative proof, not a newly reached algorithmic range. [Reconciled theorem and proof](QUADRATIC_FRAME_ACQUISITION.md) · [Existing binary forms](BINARY_FORM_DESCENT.md) · [Earlier projectors](PROJECTOR_NORM_RECOVERY.md) · [Frame splitting, including rank three](SEMISTABLE_FRAME_SPLITTING.md)

Recovering the frame does not by itself solve SVP throughout that range. Every vector of squared length at most one lies on one of the two recovered lines. Their saturated lattices therefore contain every minimum. Choosing a Hermitian unit on a line identifies it with an overideal \(I_j\supset R\), of index \(H_j\le T\), with \(H_1H_2\le T\). Exact SVP has reduced to these two unary problems. The existing shifted-trace theorem completes the search if each \(H_j^{2/n}\le1.7342\); the stronger sufficient input promise is \(T^{2/n}\le1.7342\). This conclusion combines existing methods. The scalar theorem uses a degree-200000 auxiliary construction, so this is an asymptotic complexity result, not a demonstrated practical decoder. [Unary prescribed values](DYADIC_NORM_COMPLETION.md) · [Unary shortest shells](SHIFTED_TRACE_BOUND_EXACT_SVP.md)

The old stated value-ideal criterion and the frame-index criterion are different. For \(\pi=1-\zeta\), the module \(\pi^{-3n/8}Re_1\oplus Re_2\) has minimum one, \(T=2^{3n/8}\), and \(1/\kappa=2^{3/4}>\sqrt e\). Its cap-one search misses the old advertised value-ideal range but is covered by the binary-form direction stage followed by the unary shell theorem. To prove its minimum, multiplying a hypothetical shorter first-coordinate vector by \(1+i\) would give a nonzero integral word of energy below two in the proper ideal \(\pi^{n/8}R\), impossible since such an integral word is a signed monomial. Conversely, \((\pi^{-5n/16}R)^2\) has \(T>2^{n/2}\) but \(1/\kappa=2^{5/8}<\sqrt e\), so the older value-ideal theorem solves its cap-one search. Neither headline promise subsumes the other.

## Will a better tensor estimate solve the difficult norm-four graphs?

Not on the same auxiliary lattice using the published guaranteed radius. Normalize a hidden norm-four frame in a unimodular quaternary graph to norm one. Its index becomes \(T=4^n\). The exact normalized determinant of the trace-zero tensor lattice is

\[
 \operatorname{nd}(W_0)=2^{1/6}/4<1/\sqrt2,
\]

where \(1/\sqrt2\) is the distance to the desired projectors. Since the minimum normalized subdeterminant cannot exceed the total one, sharpening its lower estimate cannot bridge this gap. The companion frame-splitting note also treats scalar twists, self-adjoint restrictions and odd Frobenius powers. These are obstructions to those radius arguments, not computational hardness results. [Exact trace-zero obstruction](QUADRATIC_FRAME_ACQUISITION.md#a-determinant-obstruction-for-high-gap-quaternary-graphs) · [Stronger related obstructions](SEMISTABLE_FRAME_SPLITTING.md#exact-limits-on-the-quaternary-graphs)

The meaningful next question is whether the equations \(P^2=P\) and self-adjointness can be used *during* acquisition to avoid listing the ambient ball. Another route remains the existing reduction from one sufficiently short ordinary vector. Neither route currently supplies a uniform quasipolynomial acquisition algorithm for these graphs. [One-call reduction](HIDDEN_FRAME_ONE_CALL.md)

## Do switch counts and tower norms explain the shortest shell?

They do not. Two masks at \(n=4096\), \(p=114689\) each switch twelve reciprocal pairs and have the same standard tower norm ideals and optimal marked unitary cubic comparison index. The placements give different exact minima:

| Placement in the first half, repeated antipodally | Squared minimum | Number of shortest vectors |
|---|---:|---:|
| \(0,1,2,3,4,5\) | \(6p=688134\) | 24576 |
| \(0,4,8,12,16,20\) | \(5p=573445\) | 24576 |

The independent audit reran both lower-shell counters and checked an attaining vector for each mask against all 2048 original congruences. The whole-shell claim follows from the counters and the proved transfer to the original lattice. No quantum computation was performed. An infinite paired construction has identical counts and comparison index but a ratio of minima growing as \(\Theta_{m,d}(p^{4(d-1)/(dm)})\). [Independent audit and asymptotic proof](PAIRED_SWITCH_PLACEMENT_AUDIT.md) · [Executable paired replay](../code/experiments/paired_switch_placement.py)

The scope matters. Standard *contractions* distinguish the finite pair: their degree-256 contraction norms are \(p^8\) and \(p^2\). There is also one nonstandard CM subfield whose relative norm distinguishes them. These examples refute a summary based only on the stated counts and norms; they do not refute acquisition from the full input. Dense periodic masks, even at any fixed density arbitrarily close to one, separately refute replacing the common-shell evaluation condition with density alone. [Density and template limits](VANDERMONDE_SWITCH_LIMITS.md)

A further diagnostic does acquire a minimum-containing space on both known examples. Their three signed scalar orbits are permuted by \(\kappa=c\sigma\), where \(\kappa(X)=-X^{-1}\). An odd number of orbits guarantees a stable one. On a stable orbit, scalar rotation changes the multiplier exponent by \((n-2)j\), which ranges over every even residue modulo \(2n\). Consequently **every involutive scalar twist of \(\kappa\)** has a minimum in each eigenspace. The complete orbit check gives six shortest vectors in each eigenspace for the first example and two for the second. Given a hidden semilinear self-isometry, multiply it by the known scalar action if necessary to make its square \(I\); an integer kernel then gives a dimension-2048 child preserving the minimum. No twist menu or supplied shortest vector is required by this selection rule. Its coverage on these examples was established post hoc from their certified shells.

The child lies over the nonstandard CM field \(K^{\langle c\sigma\rangle}\). This field has only the roots of unity \(\{1,-1\}\): it does not contain \(i\), and all roots of unity in the ambient field have dyadic order. Thus the high-order cyclotomic scalar isometry required by the current backend is absent. We have a proved minimum-preserving child on this diagnostic pair, but no new bound on solving it. [Orbit representatives, counts and hidden-input rule](PAIRED_SWITCH_PLACEMENT_AUDIT.md#post-hoc-check-of-the-two-eigenspaces)

## Can more fixed templates remove the hidden-input promise?

A quasipolynomial menu of literal, mask-independent reference ideals cannot cover arbitrary half-rate masks within the current denominator budget. One reference with \(N(F/J)^{2/n}\le c_*<2\) allows only \(O(n/\log p)\) ambiguous reciprocal pairs. Among all \(2^{n/2}\) orientations, a quasipolynomial menu covers a fraction at most \(2^{-n/2+o(n)}\). This does not exclude input-adaptive references, identifying templates up to a different scalar chart, or directly acquiring a minimum-containing subspace. [Coverage proof and hypotheses](VANDERMONDE_SWITCH_LIMITS.md#the-large-prime-and-template-obstructions)

The current common-shell proof also cannot reach the native benchmark \(p\ge2^{n/4}\) by tuning the lower degree: its necessary integrality bound fails at every proper standard level. These failures identify assumptions the next method must actually remove.

## Concrete questions sent to the other agent

1. On the paired masks above, the semilinear symmetry does recover a minimum-containing subspace without first recovering the coefficient chart. Can its nonstandard fixed-field child now be solved at bounded cost, and can the odd-orbit coverage argument be replaced by a useful input-checkable condition on a growing family? Ideal descent alone does not prove that broader coverage or price the child.
2. On the hidden norm-four graphs, can idempotence be incorporated into the search with a proved cost bound? An ambient radius improvement on the same tensor lattice is already excluded.
3. Can an intrinsic candidate rule replace the fixed reference pool and retain a minimum even when that vector is above a child's first shell? A proposed rule should be frozen before new hidden or nonprincipal tests, and all failed calls should be counted.

The paired examples were constructed to diagnose invariants and are not holdouts. The previous frozen acquisition coverage and failed work remain as recorded; none of the new shell counts should be reported as hidden-acquisition successes. [Frozen experiment](HIDDEN_FRAME_ACQUISITION_EXPERIMENT.md) · [Original handoff](ACQUISITION_RESEARCH_HANDOFF.md)

## Subsequent exchange: an adaptive rule and the signed obstruction

The other agent supplied a new adaptive chart rule, independently checked here. It assumes one oriented switch in each specified disjoint subtree of the split-prime tower, with known birth levels and fixed switches outside those groups. At a child level, relative norms give the parent locations; prescribed-norm completion resolves the two possible children of each active group. The canonical guarded family has \(\Theta(n)\) possible locations, \(\Theta(n/\log p)\) actual unknown switches, and \(2^{\Theta(n/\log p)}\) masks. It is not covered on more than a vanishing fraction by any quasipolynomial fixed menu of literal pools of size \(O(n/\log p)\). This removes a fixed-pool restriction while retaining the oriented, one-per-group promise. With the existing guards it gives the full shortest shell. [Adaptive rule](ADAPTIVE_SWITCH_LOCATION.md) · [Independent audit](ADAPTIVE_SWITCH_LOCATION_AUDIT.md)

Our audit strengthens the numerical allowance without requiring uniqueness at each level. Let \(K(d)\) count groups born strictly below degree \(d\). For fixed \(\epsilon>0\),

\[
 4K(d)\log_2 p\le(1-\epsilon)d
\]

suffices for quasipolynomial chart recovery. Keep every legal child returned by the unary norm solver. Its cofactor stays below the fixed cutoff two, each node has \(d^{O_\epsilon(1)}\) children, and the product of these bounds over the halving tower is \(n^{O_\epsilon(\log n)}\). This includes false branches and final exact verification. The stricter original allowance gives one literal ideal at each level; uniqueness is convenient, not necessary for the running-time bound. No claim is made for arbitrary signed masks.

I independently reran `gp -q -f -s 512000000 experiments/adaptive_switch_location.gp`. All four fixtures passed: degrees 32, 64, 128, and 128 with two groups. The degree-32 first ball had 8673 points and retained two intermediate ideals; the false parent was rejected at the next level, whose ball contained only zero. The single-group degree-128 case transported a minimum of squared length \(9/2\), and the two-group case recovered both locations with cofactor \(257^4=4362470401\). Some smaller-level tests are outside the sufficient quantum cutoff. The last fixture uses an LLL proposal certified by the denominator gap. These are selected classical arithmetic checks, not a quantum runtime benchmark or fresh acquisition holdout. [Exact replay](../code/experiments/adaptive_switch_location.gp)

For paired masks whose standard norms cancel, the complementary CM field is already present in the older repository. The new constructive refinement recovers the **unsquared hidden Hermitian class** there in deterministic polynomial time. More generally, with \(E=K^{\langle c\sigma\rangle}\),

\[
 \operatorname{WPic}(O_E)\simeq\operatorname{WPic}(O_K)^{\langle c\sigma\rangle}.
\]

Lenstra–Silverberg supplies the semilinear isometry, a root corrects its square, and Hilbert 90 produces an actual descending ideal and weight. The Hermitian condition forces the needed parity at the ramified prime, so integral descent holds there as well. The result includes an explicit isometry from the child's **scalar extension** to the input. It does not assert that the half-dimensional child has the same minimum in every case. [Constructive descent and independent audit source](SIGNED_MASK_CM_DESCENT.md) · [Earlier complementary-field factorization](HALF_FIELD_PRODUCT_ORDER.md)

There are precise limits on proposed aggregations. Any integral product of Galois conjugates followed by an ordinary standard norm still cancels. Sign-weighted norms reach the same exceptional field but no deeper surviving field on paired masks. A nonzero rational equivariant reading on an antipodally paired fiber of size \(h\) needs at least \(h/2\) rational coordinates; this statement does not exclude finite class-group syndromes or sparse families. Moreover a polynomial-size CRT construction in \(E\) changes every local valuation at \(p\) to a chosen paired mask's values while leaving the represented marked lattice and metric unchanged. Extra primes away from \(p\) carry the discrepancy. Thus contractions or local maxima alone cannot identify the hidden chart; a method must align the scalar or use global data. [Norm and character limits](SIGNED_MASK_NORM_CHANNELS.md) · [CRT obstruction](SIGNED_MASK_CM_DESCENT.md#a-local-obstruction-after-descent)

The peer can price the two known eigenspace fixtures and polynomially many offset/stride models by prescribed-generator comparison with explicit models. Those same model comparisons work at the parent. This closes the finite diagnostic without supplying a solver for unrestricted descended ideals. The induced action \(J-J^{-1}\) generates \(E\), but an \(E\)-linear lattice isometry is multiplication by a unit of absolute square one, hence by \(\pm1\). Recovering that algebraic action does not supply the high-order scalar isometry of the current backend. The open task is now global acquisition or a new way of solving these nonstandard CM children, with a proved cost and minimum-preservation argument.
