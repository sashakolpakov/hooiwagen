# Arbitrary metrics, unconditional preprocessing, and one-witness search

The requested unrestricted quasipolynomial quantum exact-SVP theorem remains
unproved. This continuation audits the repository's global metric reductions,
extends the finite-index counting argument beyond unimodular inputs, and
replaces an exhaustive arithmetic primitive in an isolated implementation.
The root, critical peer, proof auditor and implementation auditor challenged
these steps separately. None is counted as completing the global optimizer.
All executable checks here are classical; no quantum routine was run.

## Global reductions do not require a favorable metric

**Root: Did our preceding unitary solver accidentally narrow the original
problem?** Its implemented interface does: it accepts a supplied coefficient
basis of a canonical unitary ideal. The original target permits arbitrary
integral invariant metrics, determinants and nonfree modules at fixed rank.
The repository already contains unconditional reductions covering that larger
input class; their output must be described accurately.

The deterministic [coefficient reduction](../../COEFFICIENT_REDUCTION.md)
keeps conductor and ring rank. It constructs an integral coefficient submodule
such that every target minimizer decodes to an original minimizer. It uses
controlled approximation and the original integer energy gap; it can break
ties between original minima. Its numerical index and minimum can be huge.

The [exact shell reduction](../../EXACT_COEFFICIENT_SHELL_DOUBLING.md) instead
doubles the conductor once, keeps ring rank, preserves the minimum exactly
and produces two pure copies of its signed shell. Mixed vectors lie above
the prescribed near-minimum band. Its exact fractional target need not have
integral Gram; clearing a denominator D scales squared energies by D^2.
These are global reductions, including nonfree inputs, rather than promised
optimization algorithms.

**Proof auditor: Can we convert every resulting input to a unitary ideal?**
No scalar isometry can do that. For a unary input (I,alpha), the integral
value ideal V=alpha I conjugate(I) is unchanged by scalar isometric transport.
Canonical unitary transport exists exactly when V=R in this dyadic setting.
A common rational energy scale covers V=cR, not arbitrary V. The existing
quartic example alpha=3+sqrt(2) has determinant 49 and fails this test.

An R-stable unimodular overlattice in the same metric exists exactly when
each conjugation-fixed prime has even valuation in V. Square determinant
alone is insufficient. When such an overlattice exists, finding it leaves
the original lattice's congruences at index sqrt(det G). This is useful
preprocessing, not the removal of the search. The proof auditor supplied
the criterion and the root checked both directions.
[Normalization and overlattice proof](ALL_METRIC_NORMALIZATION_SCOPE.md).

## Counting also extends beyond unimodularity

**Root: Is the finite-index recurrence restricted to unitary input for an
essential reason?** No. Given any rational Euclidean lattice L with integral
Gram, put A=L intersect Z^d, a=[L:A] and b=[Z^d:A]. The pairing from L/A into
the character group of Z^d/A is injective, so a divides b. It need not be
perfect. The correct intersection formula is A=(L^# + Z^d)^#.

For a centered denominator coset x0=c/D, each coordinate increment has
nonnegative integer cost D*u^2+2*c_j*u. The norm character has order
D/gcd(D,2), so a fixed cost permits at most gcd(D,2)*b/D syndromes. This
gives exact counting and witnesses through squared radius B in

    O(d*a*b*(B+1)*(1+sqrt(B)))

group/arithmetic operations with polynomial bit overhead. A half-integer
center can have two zero-cost coordinate choices; both must be retained.
For rank-one integral coefficient ideals, the denominator quotient is odd
and nonzero scalar orbits have size 2n, improving the bound to

    O((a*b+n*b)*(B+1)*(1+sqrt(B))).

**Peer challenge: Does composing this with the global coefficient reduction
finish the theorem?** It gives a global exact classical algorithm, since its
integral target has a=1. It does not give the required complexity: b and B
are numerical quantities, not their written bit lengths. The previous
unitary class-count audit already shows that choosing a better scalar chart
cannot uniformly make this numerical-index strategy quasipolynomial.
[General recurrence and its scope](ALL_METRIC_NORMALIZATION_SCOPE.md#finite-index-coefficient-dp-without-unimodularity).

The proof auditor froze two nonunimodular controls at B=5. Their acquired
indices are (a,b)=(5,10) and (2,4). Complete independent Gram-ball enumeration
matches all 82 rational vectors and the prefixes [1,2,0,0,4,4] and
[1,6,12,8,8,36]. The checks cover 356 intersection residues and 172 prefix
characters. In the even case a cost fiber really has four syndromes, not
b/D=2; both zero-cost half-center choices are needed for its six norm-one
vectors. The root separately checked the two explicit membership kernels.
[Frozen finite controls](../../../code/research-audits/global-unconditional-audit-2026-12-06/nonunimodular-dp/results.json).

## A practical unconditional arithmetic primitive

The shell and saturated-embedding constructions use four squares over real
dyadic fields. Their proofs include intermediate-height compression. The
existing GP replay, however, used exhaustive search at its integer leaves.
That replay was finite evidence, not an implementation of the advertised
uniform integer primitive.

The implementation auditor wrote a separate integer backend using the
unconditional second algorithm of Pollack--Trevino, Section 4: small-prime
preprocessing, verified modular square roots, Gaussian gcds and Hurwitz
right gcds. It uses no large primality or factorization oracle. The proof
auditor independently checked the noncommutative quotient order, half-integral
arithmetic, primitivity and integralization. The root reviewed those checks
against the primary source and corrected a finite-versus-asymptotic detail
in the success-probability argument.

The adapted cutoff is integer bit length. Its separate proof establishes
unconditional expected polynomial bit time; it does not simply inherit the
paper's sharper operation count. The default source is SystemRandom; a fixed
seed is used only for reproducible tests. The isolated adapter changes the
integer primitive and preserves the original GP source. Neither the adapter
nor this arithmetic proof implements the entire global shell reduction or
the quantum canonical-filtration machinery.
[Protocol](unconditional-four-squares/PROTOCOL.md) and
[independent mathematical review](unconditional-four-squares/INDEPENDENT_PROOF_REVIEW.md).

The first frozen panel passed its 30-second total cap in **25.231 seconds**,
including Python, GP and leaf-process startup. It checked 223 integer inputs
through 1024 bits, the original quartic replay and denominator stress case,
and two additional field targets. The genuinely nonrational target
2^160+zeta_16+zeta_16^(-1) used a 640-bit integer leaf and 21 normalization
reflections. An independent verifier checked all **232 integer identities**
and both added field identities exactly. The root separately rechecked those
certificates, all ten frozen hashes and per-call trial accounting without
rerunning construction or changing the original records.
The proof auditor additionally checked that all eight returned coordinates
lie in the required real subfields, a condition separate from the norm
identity in the full cyclotomic field.

Across all calls the implementation recorded 10,797 random trials, 3,281
Gaussian gcd steps, 4,323 Hurwitz gcd steps and 55 half-integral gcd
normalizations. The GP integration covers real degrees 1, 2 and 4 only; these
timings do not establish practical performance for growing field degree.
[Implementation, full timings and scope](unconditional-four-squares/README.md).

## One witness does not require an entire theta prefix

**Root: Are we demanding more output than the original problem needs?** Yes,
the theta method supplies more. The exact-SVP target only needs one minimum
vector. The peer therefore checked alternative single-witness operations
without assuming that a full prefix or every occupied coset is necessary.

**Peer: Would a conformal augmentation suffice?** Every shortest coefficient
word is conformally indecomposable. Selecting the cheapest Graver element
is consequently exact homogeneous SVP again. Ordinary convex minimization
on the entire lattice selects zero. A useful augmentation theorem must price
its nonzero moves and prove coverage; naming the best-move oracle does not.

**Root: Could tensor amplification turn an approximate algorithm into exact
search?** Powers over the cyclotomic ring change the objective from av(h)^k
to av(h^k). Even two written candidates can reverse order. More decisively,
the verified degree-32 unitary ideal has minimum 3, but its seventeenth power
has minimum 1 by the source's explicit polarized order certificate. Its
shortest generators have no seventeenth root in the original field.

Ordinary pure tensors do preserve the powered energy, but amplifying an
integer gap at minimum of order n requires tensor degree of order n. Even
the explicit symmetric feature dimension is then exponential. These are
failures of the stated proposals, not impossibility theorems for all
augmentation, implicit tensor or quantum methods.
[Exact arguments and certificates](ONE_WITNESS_AUGMENTATION_AND_POWERS.md).

## Residue recovery avoids the large index, once readings are supplied

**Peer: Is there a different operation already priced in the repository?**
Yes. Projective residue descent constructs a twisted double whose canonical
filtration isolates the field line of a minimum. Diagonal intersection then
gives a small ordinary-lattice leaf. Its potentially huge index contributes
only its logarithm to the cost, and wrong branches are included in the bound.
This genuinely avoids explicit quotient enumeration.

**Root: Must we predict a dense set of residues?** Only for the stated
unknown-common-scale route. Absolute quotient readings at O(log n) roots
already suffice at the native exponential prime scale. The peer therefore
checked this weaker requirement too. The reviewed calibrated-coordinate,
digit-window and predictor theorems still assume informative reports or
agreement; they do not construct the required lists on every input.
Completing the lists with every residue costs exp(Omega(n log n)), even
before enumerating choices of sites. This is the cost of that brute-force
completion, not a lower bound on an input-aware predictor.

**Root: Could the deterministic half-field factors force an easy quaternion
trace search instead?** Their class components are intrinsic. At degree 64,
the existing exact class numbers give factors of sizes 17 and 21,121.
Exactly 337,920 of the 359,057 unitary classes have both components
nonprincipal. Even allowing either principal side covers only about 5.887%.
The favorable degree-32 behavior does not generalize.

The peer also proved, and both other proof reviewers checked, a useful
scope lemma: a minimum in the canonical quaternion metric with reduced norm
ideal (b)=aO must have b=a and energy a. Write b=a*e^2 for a real unit.
Dividing the vector by e gives energy a, while AM--GM gives its original
energy at least a; equality forces e^2=1. A small rational norm ideal cannot
hide a high-energy minimum. This argument uses the canonical metric.
The existing trace algorithms remain useful under their supplied norm and
probe bounds, but those bounds are not acquired globally.
[Reviewed sources, exact costs and scope](PROJECTIVE_SINGLE_WITNESS_ACQUISITION_AUDIT.md).

The remaining obligation is an unconditional, uniformly priced operation
which obtains a minimum-bearing branch or directly selects one minimum from
the written arbitrary input. Metric normalization and four-square arithmetic
are now better understood and partly implemented, but they do not perform
that selection.

The [root artifact review](../../../code/research-audits/global-unconditional-audit-2026-12-06/all_metric_root_verification.json) checks the
frozen sources, arithmetic certificates, trial accounting, finite-control
prefixes and local document links. It preserves the original experiments
and benchmark records. This supplements the mathematical discussion; it is
not a whole-repository formal verification.
