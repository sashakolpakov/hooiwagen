# Sparse profile rigidity, acquired directions and unary readout

The audit restored the sparse-subset proposal's existing arithmetic foundation.
Every positive integral dyadic field profile of normalized trace at most K
has at most exp(O(K^4 log^8(2K))) nonzero power-basis coefficients, uniformly
in conductor degree. Both mathematical agents checked the proof against
the primary quantitative Fourier theorem. The same sparsity proof and the
allocation bound below were subsequently located in CORRELATION_ROUTE and
SHORT_GALOIS_CLASS_RELATIONS; these are recovered results, not new theorems.
FOURIER_SQUARE_RECOVERY already gives a stronger complete profile bank in
2^O(K^2 log^2(2n)) at every ring rank. It needs neither an integral
norm factor nor a sum-of-squares decomposition. The dependence on K and
the cost of realizing a profile in the lattice remain explicit; this does
not complete the requested unrestricted quasipolynomial algorithm.

## Socratic exchange

**Root:** Can sparse support be guaranteed from arithmetic, rather than
hoping a sampled tensor index contains a good guess?

**Peer:** At energy two there is an exact list of only n possible profiles,
valid at every ring rank. Higher positive profiles need not be sums of
integral norm squares: the family 1+t+t^2 already gives a trace-three
counterexample. Sparsity must not be inferred from such a factorization.

**Root:** Extend the integral coefficient vector a to (a,-a) on the cyclic
group of order 2n. Its Fourier transform is positive on the odd characters
and zero on the even ones, so its Fourier algebra norm is the energy K.
Quantitative Cohen decomposition bounds its total coset weight. Does the
half-period antisymmetric projection kill every nonsingleton coset?

**Both reviewers:** Yes. Every nontrivial subgroup of a cyclic group of
power-of-two order contains its element of order two. Only singleton
terms survive the projection. Hence twice the coefficient l1 norm is
bounded by the decomposition weight. This gives a complete sparse bank,
not merely a nonzero success probability for a proposal distribution.

**Root:** Can the bank use fewer observables than embedding coordinates?

**Proof auditor:** The 2s moments sum j^r Q_j distinguish all s-sparse signed
correlation profiles exactly. Vandermonde uniqueness and Prony recovery
apply, provided the decoder tries all possible support sizes; an early
Hankel minor can vanish because weights have different signs. This is an
exact arithmetic encoding, not a numerical conditioning theorem.

**Root:** Does this already solve profile realization in rank one?

**Both reviewers:** No, but its remaining cost can be written explicitly.
For L=(I,h), put A=h I bar(I). A vector with profile alpha corresponds to
an integral ideal J with J bar(J)=(alpha)A^-1, followed by a norm-compatible
prescribed-generator decision. A split prime pair of exponent t gives t+1
allocations. The full number is at most exp(O(n log K/log n)). This is an
unconditional bounded-cap subexponential algorithm after pricing the
profile bank and quantum factoring, not the target quasipolynomial bound.

Refreshed proofs, links to existing results and exact remaining parameters are in
[COHEN_SPARSE_POSITIVE_PROFILES](COHEN_SPARSE_POSITIVE_PROFILES.md) and
[UNARY_PROFILE_ALLOCATION_BOUND](UNARY_PROFILE_ALLOCATION_BOUND.md).

## The stronger existing bank and the phase target

[FOURIER_SQUARE_RECOVERY](../../FOURIER_SQUARE_RECOVERY.md) already contains
the sparse sampling argument relevant to the user's suggestion. A profile
of energy at most K lies in a scaled convex hull of known Fourier atoms.
Some O(K^2 log n) atom tuple rounds to every retained integral prefix.
The rational convex-prefix search counts rejected prefixes as well, giving
complete profile acquisition in 2^O(K^2 log^2(2n)) at every ring rank.
The sampling distribution need not be supplied to the deterministic search.
This is stronger than enumerating the Cohen coefficient-support bound.

The [dense-profile and block note](POSITIVE_PROFILE_SUPPORT_LOWER_BOUND.md)
checks a literature family whose energy is O(log^3 n) but expanded support
is Theta(n). Its monotone integer coefficients have fewer than K nonzero
differences, however. They admit O(K) geometric blocks, O(K log n) circuits
and exact difference-moment decoding. Dense support therefore does not
exclude the proposed sparse structured tensors. This gives an additional
representation, not new bounded-cap coverage beyond the full Fourier bank.

A useful composition is the
[Fourier allocation-relation list](FOURIER_ALLOCATION_RELATION_LIST.md).
For fixed profile alpha and D=(alpha)/(h I bar(I)), every principal change
between allocations has a norm-one generator w with denominator dividing D.
Then u=alpha*w is integral and A(u)=av(alpha)<=K. The existing Fourier
list therefore acquires ALL such homogeneous changes in
2^O(K^2 log^2(2n)) time, improving the earlier coefficient-sphere parameter
bound. It still must locate an allocation J with J bar(J)=D and [IJ]=0.
Tensoring functions only of alpha is constant across this allocation box;
phase-sensitive or class-sensitive information is needed to select the
target class. Existing class-guided and descent methods remain available.

The separate [minimum-three example](FIELD_NORM_WITHOUT_INTEGRAL_PHASE_FACTOR.md)
shows why field-norm compatibility alone does not guarantee an integral
spectral factor for a chosen anchor. It is solved by the existing bounded
profile descent theorem and is not presented as a global hardness family.

## Sharper low-energy structure

The [cutoff-two classification](TRACE_TWO_PROFILE_RIGIDITY.md) lists
1, 2, and 2+/- (zeta^j+zeta^-j), 1<=j<n/2. Three acquired trace observables
distinguish them. A degree-n field polynomial with an O(log n) arithmetic
circuit has exactly these roots; its representation does not find its
integral zeros automatically.

The same note proves a directly acquired unary minimum-three certificate:
for an attained energy-three vector v, an odd sum of the correlations
v^T G J^j v over odd j<n/2 excludes all field-norm profiles at energies one
and two. This proves minimum three for the growing arbitrary-metric family
h=1+t+t^2. It correctly declines on canonical unitary profiles.

## Three new frozen practical runs

The [complete basis-direction bank](basis-direction-product-bank/README.md)
processed all 248 saved metric-basis columns and 48 distinct orthogonal
flags. It returned four exact minima and four UNKNOWN outcomes, with
independent checking, in 60.541121 seconds. Inherited preparation is
reported separately. The old graph regression is now exact at minimum
six: the useful direction was an energy-eight basis column, and its
sharp pair score is 1/2. Its recomputed fourth-power Fock score is
1024/1225, while powers one and two fail. The old successful chart was
not supplied. All 37 sealed hashes remained unchanged.

The [sparse spectral unary backend](sparse-factor-unary-theta/README.md)
then ran on eight fixed G,J inputs in 1.948142 seconds, including fixture
construction, sealing and independent checking. It returned six exact
answers and two preserved UNKNOWN outcomes. Its main new result is the
degree-32 nonfree child: 142 complete-order sparse-factor attempts acquire
1-zeta^2+zeta^8, a verified canonical embedding, and an exact empty positive
prefix through energy two. Independent computation examines all 193
denominator cosets and obtains [1,0,0]. An input basis word attains three.
The degree-16 ideal child similarly acquires an integral embedding and
excludes all 512 coefficient words through energy two. All 20 sealed
hashes remained unchanged. No archived minimum or class label is a premise.

These timings are separate new-run aggregates, not a cold end-to-end
portfolio time. Each README records inherited acquisition costs and
overlapping timing intervals. No quantum computation was executed.

The subsequent [orthogonal-sum processor](orthogonal-sum-readout/README.md)
ran from G,J and the saved verified metric basis U in 12.240167 seconds,
including independent checking. It tested 91 orbit projectors, rejected 88,
and acquired three index-one orthogonal splits. Four fresh unary calls
certified the finite-index parent and both nonfree parents at minimum three.
The balanced parent is thus solved without supplied child certificates.
All 37 sealed hashes and three corruption checks passed. Root separately
[checked](../../../code/research-audits/global-unconditional-audit-2026-12-06/orthogonal-sum-readout/ROOT_REVIEW.json) the hashes and all eight
original-metric witnesses; an initial root review's schema typo is recorded.
Five standalone projector declines remain UNKNOWN, even where another
processor already has a certificate. The portfolio covers six of eight
parent inputs; the two dense graphs remain unresolved.

## Root verification and certificate composition

The new [root verifier](../../../code/research-audits/global-unconditional-audit-2026-12-06/verify_profile_acquisition.py) checks saved artifacts
without rerunning either optimizer. Its [PASS record](../../../code/research-audits/global-unconditional-audit-2026-12-06/profile_acquisition_verification.json)
verifies 57 sealed hashes, 16 original-metric witnesses, three canonical
embedding identities, 17 Python sources and six exact signed moment
controls, including vanishing initial moments. Its internal time was
0.255636 seconds.

It also binds the new degree-32 unary input exactly to the unresolved child
in BOTH preserved parent-cover runs and checks the lifted witness in the
original 64-dimensional Gram. The parent cover excludes every candidate
through energy two except that child; the new child certificate excludes
those candidates as well. Thus the unequal nonfree parent now has a
composed minimum-three certificate. The original UNKNOWN records are
preserved. Combining this certificate with the basis-bank results resolves
five of those eight parent inputs.

A separate [balanced-sum verifier](../../../code/research-audits/global-unconditional-audit-2026-12-06/verify_balanced_sum_composition.py)
then checks an exact marked orthogonal decomposition of the balanced
64-dimensional parent into two copies of the newly certified unary input.
The block transport has determinant -1 in each child; no class label is
used. Its [PASS record](../../../code/research-audits/global-unconditional-audit-2026-12-06/balanced_sum_composition.json), in 0.028927 seconds,
certifies parent minimum three without another search. Thus the composed
certificates now resolve six of the eight parent inputs. Only the two
dense graphs remain unresolved in this fixed panel. This certificate
composition is distinct from an end-to-end generic decomposition run.

The general target is still active. The existing Fourier bank already prices
complete profile selection at polylogarithmic energy. The new implementations
repair concrete direction and readout failures. Unrestricted normalized energy
and uniform nonfree/higher-rank realization remain required; conditional
success of a tensor bank is not counted as their solution.
