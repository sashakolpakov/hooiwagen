# Sparse carry contractions and exact residue-value acquisition

Superseded in part by the [prime-power continuation](SPARSE_PRIME_POWER_TENSOR_CONTINUATION.md):
all unramified higher layers are now acquired, and the current benchmark
interval is 34..45. The results and timings below retain their earlier scope.

The global unconditional quasipolynomial exact-SVP goal remains open. This
continuation supplies a new exact arithmetic operation for sparse tensor
banks, an optimal formal carry supplier, and independently checked progress
on the remaining coupled benchmark. These results do not count as the
requested arbitrary-input theorem.

## A new positive consequence of sparse tensoring

The [recursive tensor-JL construction](SPARSE_RECURSIVE_TENSOR_JL.md) already
prices all small-support subspaces without expanding the ambient tensor.
The present advance concerns arithmetic normalization of combinations.

Give explicit finite fields F_Q contained in F_q, q=Q^f, and P local
polynomials f_i in R variables, each of degree at most k. The new
[exact residue-span construction](SPARSE_LOCAL_NORM_VALUE_SPANS.md)
acquires the entire F_Q-linear span

    span{(Norm(f_1(x)),...,Norm(f_P(x))) : x in F_q^R}

in (k+1)^O(R) times a polynomial in f, P and the written field data.
The statement is uniform over these inputs. It does not assume a good
sample, a successful relation, or a small unknown subset of the field.

For k<Q, the coefficients of the norm polynomial are a tensor of
Frobenius-twisted coefficient vectors. Base-Q digit uniqueness prevents
coefficient collisions. Iterated row-space compression acquires its
dependencies while keeping at most P coefficient rows at each step.

For Q<=k, collisions are handled by finite cyclic carry states. On the
nonzero-coordinate stratum, exponents are reduced modulo q-1. Each base-Q
position has R carries in

    {0,...,floor(k/(Q-1))}.

The norm coefficient at a canonical exponent is a trace of a product of
small transfer matrices. The algorithm propagates spans of tuples of these
matrices, with a mask excluding the redundant all-maximal digit string in
each coordinate. All zero-coordinate strata are included separately.
This is exact finite-field algebra; no numerical JL sketch or field-wide
sampling is used in this operation.

The root, peer and independent auditor converged on this construction and
checked uniqueness and bounds of cyclic carries, the digit mask, coefficient
descent to F_Q and the zero-coordinate cases. The
[independent rank audit](FINITE_FIELD_NORM_VALUE_RANK_AUDIT.md) also retains
a valid alternative based on zero flats and finite-field character sums.
The latter explains the failure of blind sampling at small primes; it is
not required by the final exact carry algorithm.

At an acquired Gaussian prime, module CRT separates the local inputs.
Local value spans combine by coordinatewise products of
basis vectors, with dimension at most P after every merge. Their annihilator
gives all first-layer divisibilities of the supplied raw product-norm bank.
Dividing the corresponding Gaussian-integer combinations by that prime
therefore yields additional integer-valued columns. This strengthens
combinations rather than only the separately normalized product rays.
The ramification factor is retained in the norm reduction. At the dyadic
Gaussian prime the residue field has two elements, so every positive
ramification power is the same function as the first power; this first
layer also needs no local degree increase.

The operation extends to the existing individually primitive-normalized
product dictionary. At a local residue size q>k, reduce the primitive
linear forms and use the tensor algorithm. At q<=k, reuse the exact
value-ideal enumeration with T=ceil(k/(q-1)); every column's extra minimum
valuation is less than T. One shared table of size q^(RT)=exp(O(kR))
therefore acquires their JOINT normalized leading residues. A CRT word
attaining each column's local minima calibrates its scalar by one actual
Gaussian norm evaluation. This retains polynomial dependence on original
coefficient height and does not assume that columns attain their minima
at the same physical word.

For high multiplicities on at most t distinct factors, the existing weighted
valuation argument strengthens this further: every minimizing word has each
primitive factor valuation below t. A shared modulus p^t therefore determines
the entire normalized residue function. The small-prime table costs
t^O(tR), with numerical total degree and explicit output bits still charged
by subsequent contractions. Root, peer and auditor checked this extension.

The boundary is precise: after a combination has been divided by that
prime, its next residue requires higher precision. The first-layer theorem
does not price all higher prime-power layers, including ramified layers.
It also does not establish that the strengthened bank forces a field-line
cover or excludes every below-minimum threshold. Those are additional
obligations, not assumptions in the residue-span operation.

There is also an exact full-saturation acceptance test. For d independent
integer-valued columns, acquire a nonsingular actual evaluation matrix E.
At every Gaussian prime rho dividing det(E), compute the complete residue
rank r. If r=d, no local correction is needed. If
v_rho(det(E))=d-r, all positive Smith exponents of the true evaluation
module equal one; the acquired first-layer divisions are complete there.
Passing at every prime certifies the full integer-value lattice. A failed
test remains unresolved; a sampled determinant need not be optimal.

The [single finite-field control](finite-field-norm-span-control/README.md)
passes all eight fixed cases and all 187 independently enumerated points.
The checker uses multiplication-matrix determinants for norms and compares
whole spaces and annihilators on every zero-coordinate stratum. The ranks
are 2, 3, 3, 3, 6, 8, 8 and 13. It checks exponent wrap-around, relations
supported at zero, and the separate large-Q tensor computation; all three
corruptions are rejected. The wrapper takes 0.395463 seconds, with a
0.013764-second source seal separately. This tests the exact finite-field
operation, not the number-field calibration, full-saturation acceptance
test, or large-extension performance. No quantum routine is executed.

## Optimizing formal Frobenius carries without enumerating an orbit

The [sparse optimal supplier](SPARSE_OPTIMAL_FROBENIUS_CARRIES.md) handles
a different carry problem. On a multiplication-by-ell class orbit of
length L, let b be a sparse integer exponent array of mass B. It finds

    min_t ||b+(ell I-S)t||_1

exactly once the sparse orbit coordinates are acquired. Every optimum
has |t_j|<=floor(2B/(ell-1)). Finite-state min-plus matrix powering
contracts the long zero gaps in polynomial work in B and log L. Positive-
cost backtracking recovers a sparse residual and a compressed equality
transcript. Quantum order/discrete-log acquisition supplies the orbit
coordinates with its stated joint bounded-error cost; the subsequent
optimization is exact classical arithmetic. Numerical B is charged.

The [physical height checks](PHYSICAL_CLASS_RECIPROCAL_PREFLIGHT.md)
prevent overclaiming its lattice coverage. Small formal carry mass on
distinct physical prime pairs already forces a small raw binary box.
For high-multiplicity prime intervals, same-prime digit carries can be
tautological and must be retained without a false height charge. The
extended argument charges only nontrivial matches and bounds the number
of prime intervals. It carefully distinguishes a padded binary cube from
an originally clipped interval. These are restrictions on that formal
representation, not on general sparse tensor corrections.

## Practical result: exclude two more energies

The [fixed sparse-closure batch](coupled-sparse-closure-batch/README.md)
completed once and passed independent checking. It improved the remaining
dimension-32, degree-16 coupled case to

    33 <= minimum squared length <= 45.

The exact minimum remains UNKNOWN. The fixed menu admitted threshold 31
with 98 positive anchors and threshold 32 with 780; it declined threshold
33, with 3,585 anchors, by its previously fixed 1,000-anchor limit.

One new filter acquired both sets from the four frozen potential arrays.
The two macrographs tested 221,632 zero-run prefixes. Threshold 31 had no
retained edges; threshold 32 had 210. All 878 prescribed start contexts
were excluded. The second graph exercised 105 successful relaxations,
so this run tested nonempty graph propagation as well as empty graphs.

The independent checker reconstructed every prefix and compared all
21,012,136 table bytes using a different one-digit recurrence. It made
14,661 one-digit action attempts, used 3,120 anchor spot reads plus four
corruption-control reads, and rejected three corruptions. All 26 frozen
hashes and 1,761 artifact hashes matched. No older optimizer or checker
was rerun; the root's additional review was read-only.

The whole new wrapper took 11.012647 seconds; its source seal took
0.004451 seconds separately. The four successive certificate stages,
including their seals, total 30.926500 seconds. Including the precisely
measured inherited metric preparation gives 30.989446 seconds; charging
the full older worker and shared fixture instead gives 34.783442 seconds.
These are alternative accounting totals, with no double-counting of
nested preparation. They are not a cold replay of the whole portfolio.

## Socratic result and next obligation

**Root:** Can sparse tensoring improve acquisition itself, rather than just
the size of an already supplied certificate?

**Auditor:** At large residue characteristic, the Frobenius coefficient
tensor gives exact value dependencies without expansion. At small
characteristic, ordinary digit collisions need explicit treatment.

**Root and peer, independently:** Treat those collisions as bounded carry
states, preserve cyclic closure, and compress the reachable matrix spans.

**Auditor:** The carry bound and canonical-digit mask check. Add the zero
strata and descend coefficient equations to the base residue field. This
gives an exact first-layer algorithm, not merely a sampling heuristic.

**Root:** Does that finish the intended global algorithm?

**Peer and auditor:** No. It gives a stronger acquired arithmetic bank.
Higher valuation layers, ramified normalization, and a uniform guarantee that
affordable corrected equations yield the required readout or exclusion
remain to be proved. The successful sparse contraction must be retained
in that further search.

The benchmark portfolio is still seven of eight exact. The unrestricted
research goal remains active.

The [root's read-only integrity check](../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse_carry_residue_verification.json)
passes: 35 frozen manifest entries, 1,775 inventory entries, 17 source ASTs,
15 documents and 192 local links. Its explanatory-document hashes are
point-in-time snapshots. An [initial link-parser failure](../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse_carry_residue_verification_initial_failure.json)
is retained: mathematical code was mistaken for a Markdown link. Excluding
code corrected that verifier; no frozen experiment source or result changed,
and neither producer nor independent checker was rerun.

A [component-based closure proposal](coupled-component-closure/PROPOSAL.md)
was saved unexecuted at this checkpoint; its later
[single run](coupled-component-closure/README.md) excludes threshold 33.
Negation is an automorphism of the complete signed
macrograph, so a path from u to -u must have all its macroedge endpoints
inside a negation-invariant strongly connected component. Zero-run
intermediate states remain unrestricted. This prices a potential reduction
of the remaining finite readout, without assuming component sparsity or
changing the previous frozen size gate.
