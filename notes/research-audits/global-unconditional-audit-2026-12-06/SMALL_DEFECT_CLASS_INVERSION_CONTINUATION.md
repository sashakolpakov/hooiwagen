# Sparse class inversion and coupled boundary certificates

The [subsequent sparse-carry continuation](SPARSE_CARRY_AND_RESIDUE_SPAN_CONTINUATION.md)
adds exact first-residue value-span acquisition for norm combinations and
a new independently checked batch yielding **33 <= minimum <= 45**.
The interval statements below retain the chronology of the earlier runs.

The unrestricted quasipolynomial quantum exact-SVP goal is still open.
This continuation proves an input-derived inverse in a measurable class-box
regime and tests its classical readout. It also develops a separate exact
boundary certificate for the remaining coupled graph. These partial results
do not count as completion of the requested global theorem.

## What sparse pinning already supplies

The [preceding continuation](SPARSE_CLASS_PINS_AND_MODULAR_READOUT.md)
uses the complete homogeneous class-relation list and the unitary height
bound to choose polylogarithmically many allocation coordinates. Enumerating
their values yields quasipolynomially many slices, each injective in its
ideal-class image. The right sparse index is therefore guaranteed to occur.
Recovering a tuple for a specified target class remains a distinct operation.

This preserves the user's sparse-tensor idea. The
[recursive tensor sketch](SPARSE_RECURSIVE_TENSOR_JL.md) already prices
small-support searches without expanding the full tensor. After isolation,
two-sparse true coefficient equations exist. The missing uniform assertion
concerns their strength under affordable arithmetic normalization, mixed
tensor corrections and conditioning, with an exclusion alternative for
thresholds below the minimum. Neither injectivity nor norm preservation
alone establishes that assertion.

## A constructive inverse when few classes are missing

Write an acquired class box as

    Phi : B=product_i {0,...,L_i-1} -> H,
    Phi(a)=sum_i a_i g_i,
    N=|H|, M=product_i L_i, delta=N-M.

Assume injectivity is already certified. Presentation acquisition and that
certificate remain charged. The [Fourier-complement construction](NEAR_TILING_FOURIER_CLASS_INVERSION.md)
computes each missing-set Fourier coefficient by a product of short
geometric sums. Uniform characters, amplitude encoding divided by 2 delta,
and Fourier inversion produce a uniform missing class on a branch of
probability 1/(4 delta). All holes can be acquired with bounded error in
polynomially many calls in delta: a simple unamplified bound is
O(delta^2 log((delta+1)/epsilon)); amplification improves this to
approximately delta^(3/2), with logarithmic confidence overheads. Each
call has polynomial written-bit and precision cost. It requires neither
membership testing nor inversion of Phi.

Given the complete hole set T, the [exact marginal inverse](KNOWN_HOLE_CLASS_BOX_DECODER.md)
uses

    (1-X^(L_i g_i)) F_(-i) = (X^g_i-1) 1_T.

When gcd(L_i,ord(g_i))=1, a sparse cyclic difference and its known sum
determine every queried marginal. Generalized CRT in explicit group
coordinates finds the hole positions. Each coordinate uses the same parent
hole set, avoiding a loss of density from recursive digit removal.
Polynomial work in delta, the numerical sum of digit lengths and the
written data recovers the tuple or excludes the target. Power-of-two digit
lengths meet the coprimality condition in the relevant odd class group.
Positive answers are checked exactly; quantumly acquired negative answers
retain the stated bounded-error scope.

Exact tilings instead admit the classical Hajós recursion: find a digit
that is a whole cyclic subgroup, quotient it out, and reverse the process.
The source and its recursion are stated by
[Corrádi, pages 119–121](https://www.acta.hu/download.phtml?id=2269).

The [one frozen classical control](known-hole-control/README.md) passes all
270 targets in eight groups, including noncyclic groups, and retains two
unsupported cases. It takes 0.063535 seconds including process startup;
the 0.000548-second source seal is separate. Its supplied holes are acquired
by complete enumeration of these tiny controls, explicitly charged. No
quantum routine or physical SVP decoder is executed by this control.

## A broader acquired reference for noninjective boxes

The [sparse-variance extension](SPARSE_VARIANCE_CLASS_BOX_INVERSION.md)
uses the complete homogeneous relation list to compute exactly

    S=min_(lambda in Z>=0) sum_(h in H) (m(h)-lambda)^2,

where m(h) is the number of binary allocations in class h. The collision
formula evaluates S without enumerating the class histogram. Integrality
bounds both the support and l1 norm of its deviation by S. A product
Fourier formula then acquires that full signed deviation, including each
integer coefficient, with bounded-error polynomial cost in S.

For small S this supplies the actual class counts. The repository's
existing odd-order reciprocal factors and minority-pin method then give
joint target readout: at most log2|Delta| genuine pins isolate one tuple.
Each conditional query reduces to two parity-restricted lattice counts
in that many variables, priced by the explicit Barvinok bound. These
readout methods are credited to the earlier notes in the theorem; the
new composition is the input-acquired signed class histogram.

The [dyadic counting-bit interface](DYADIC_CLASS_COUNTING_BIT_INTERFACE.md)
keeps the counting encoding independent of original Gram height beta, using
existing class-order and reduced-representative bounds. These measured
regimes retain QP(n)*poly(beta) cost at polylogarithmic profile cap. The
inference does not hold for arbitrary abstract group encodings. Uniformly
small S remains unproved; no quantum implementation is claimed.

## Rigidity must be checked against physical height

The one-hole binary specialization has a deterministic inverse. It also
forces the charges, up to signs and order, into a binary radix chain.
The consecutive two-plus-one principal relations and the unitary height
bound then imply

    r <= 1 + (3/(2c)) log K,  c=log(7/2)/8.

Thus its raw allocation box is already K^O(1) in the physical lattice
regime. This branch must not be counted as newly solved difficult lattice
coverage. The [complete proof and scope](NEAR_TILING_FOURIER_CLASS_INVERSION.md)
make that distinction explicit. No corresponding uniform small-defect
height conclusion has been proved here.

The [relation-incidence audit](NEAR_TILING_RELATION_INCIDENCE_QUESTION.md)
does prove r independent relations of supnorm two when delta<2^(r-1),
by Minkowski's second theorem. It does not acquire a sparse basis or bound
how often coordinates occur. A precisely stated weighted relation-packing
bound would combine with height to make the raw box small; that bound is
left unproved. The recent geometric stability theorem cited there does not
supply its growing-dimension incidence or acquisition guarantees.

The precise remaining class-box assertion is an affordable, input-derived
alternative for every relevant target: small enough multiplicity deviation
for the new inverse, another already-priced class decoder, or a certified
exclusion. Sparse pins can leave exponentially many holes, and the variance
S can also be large. The present results do not bound those parameters or
give this alternative uniformly. This identifies a concrete coverage
question rather than unspecified certificate discovery.

The independent [small-defect structure audit](SMALL_DEFECT_STRUCTURE_AUDIT.md)
also proves that each deleted-digit image consists of at most delta cyclic
intervals, using translation by 2g_i. This bounds endpoint complexity within
one marginal, but does not give the required joint relation-incidence bound.

## A different correction for the coupled graph

The [Bellman construction](coupled-bellman-potentials/PROPOSAL.md)
keeps the acquired six-register congruence and its negacyclic boundary.
Let Fh(u) minimize the length-n path cost plus h of the negated terminal
state, with a positive first x digit. Every relevant closed word can be
rotated and signed to use that condition. Its cost q satisfies

    Fh(u)-h(u) <= q.

A pointwise gap above the threshold therefore certifies exclusion without
an all-pairs boundary table. The local minimizations are exact parabola
envelopes, O(P) in the digit alphabet instead of O(P^2). The run uses at
most four exact unsaturated potentials, independent replay, fixed resource
caps and UNKNOWN if no certificate passes. The finite state count is charged.

The [single sealed execution](coupled-bellman-potentials/README.md) passes
independent checking in **16.775363 seconds**, including compilation and
checking. All 20,864 prescribed sparse incumbent proposals are charged.
Proposal 499, the difference of written metric-basis columns 8 and 22
(zero-based), improves the original-coordinate energy from 48 to **45**.
The acquired recurrence is still U7/V4 with six pending residues. The new
strict cap is 44. Its eligible set has 1,333,742 boundary states; four
increment gaps are 2, 11, 16 and 16. None excludes the cap, so the frozen
mathematical outcome remains UNKNOWN.

The independent checker compares all **19,922,944** saved potential values,
reconstructs the original metric and recurrence, checks 60 envelope controls,
20,000 tiny paths with 250 actual closures, and rejects three corruptions.
No optimizer is rerun. Input copy/seal costs another 0.019560 seconds.
The reused metric-basis preparation costs 0.062947 seconds, already contained
in its old 3.564375-second worker. A conservative total adding that full old
worker and its 0.292569-second fixture is 20.651865 seconds; do not add the
overlapping preparation again. This is not a cold replay of the portfolio.

There is an additional, explicitly posthoc deduction from the checked
arrays. For the same genuine closed word at u, h_k(u)<=q+h_(k-1)(u),
so h_k(u)<=k q. The global minima 2, 44, 76 and 110 give lower bounds
2, 22, 26 and **28** after division and integer rounding. Words above the
cap and the x=0 branch also respect this bound. Thus the saved certificate
proves **28 <= mu <= 45**, without changing the frozen UNKNOWN status.
Both root and auditor independently checked this deduction.

## Socratic checks retained

**Root:** Does a guaranteed correct sparse index already invert the target?

**Auditor:** It removes collisions, but not the target translate. If the
injective box has few missing classes, its sparse complement does give an
inverse through a cyclic difference equation.

**Peer:** The complement itself can be acquired from its product Fourier
formula. The normalization and coupon cost must be included; the outcome
has bounded error rather than a free exact completeness certificate.

**Root:** Is the one-hole physical example a new hard family solved?

**Peer and auditor:** No. Signed radix rigidity gives short principal
relations. Height makes the raw box small already. General small defect
and arbitrary target slices need separate coverage arguments.

**Root:** Does finite transfer memory make closure free?

**Practical agent and auditor:** No. A verified Bellman potential can
certify every closed path simultaneously, but a free path need not close.
The source must preserve the terminal sign, and a failed gap must remain
UNKNOWN. Source review caught modular reduction before memory selection;
boundary controls also need a modulus where residue negation is nontrivial.

**Practical agent:** The fixed sparse proposal list found a word of energy
45. All four potential passes were exactly replayed, but their increment
gaps were too weak to exclude cap 44.

**Root and auditor:** The saved potentials nevertheless certify a lower
bound of 28 by h_k(u)<=kq. Keep that useful bound, the improved word and
the UNKNOWN outcome together. Four finite passes give no global coverage
guarantee.

No frozen earlier run is rerun or reinterpreted. The original portfolio
remains seven of eight exact. The remaining coupled case now has the
verified interval [31,45], and the unrestricted goal is still active.

## Further checked readout and reference improvements

The [quotient-background extension](QUOTIENT_BACKGROUND_CLASS_INVERSION.md)
acquires the best integer reference on a small explicit group quotient,
then Fourier-recovers its signed exceptions. It prices both quotient and
full-group conditional counts. A product-group example reduces exponential
constant variance to two using a three-element quotient. Uniform successful
quotient selection remains unproved; the physical radix-height caveat remains.

A [separate frozen same-state scan](coupled-bellman-gap-cover/README.md)
computes min_(u in E) max_k (h_k(u)-h_(k-1)(u))=30. This first strengthens
the interval to **30 <= mu <= 45**. The scan costs 1.175683 seconds plus a
0.006025-second seal, visiting all 4,980,736 indices once. Its complete eligible
histogram and attaining state are saved and independently reviewed. There
are ten canonical states at the bound 30; these are relaxation states,
not claimed physical words. No Bellman pass or optimizer is repeated, and
the original UNKNOWN record remains unchanged.


The [dyadic counting-bit interface](DYADIC_CLASS_COUNTING_BIT_INTERFACE.md)
now discharges the original-height caveat for the ordinary dyadic class
application: the counting encoding is independent of Gram height beta,
retaining QP(n)*poly(beta) cost in the measured small-variance regimes.

The [complete sparse-anchor closure](coupled-sparse-anchor-closure/README.md)
excludes threshold 30. All ten canonical anchors, 140 signed actions and
2,240 zero-run prefixes are checked; no affordable macroedge survives.
Independent one-digit DP agrees at every start. The single run takes
1.929149 seconds including checking, giving **31 <= mu <= 45**. Earlier
UNKNOWN records remain unchanged. The [finite-locus proof](SPARSE_ANCHOR_CLOSED_WORD_READOUT.md)
prices this readout without asserting uniform small-locus coverage.
