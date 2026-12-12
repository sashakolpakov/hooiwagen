# Global canonical-unitary theta transfer and its remaining cost

The requested unrestricted, unconditional, practical quasipolynomial exact-SVP
algorithm remains unproved. This continuation broadens the preceding
split-prime solver to **every supplied canonical unitary ideal basis**, proves
and implements its exact counting and witness operation, and independently
checks its numerical-index cost. It also improves the concrete degree-64 joint
calculation and tests several proposed ways of removing that index dependence.
All implementations here are classical. No quantum routine was executed.

## From one prime to an arbitrary written ideal

**Root: Is integral energy still enough when the ideal has several poles?**
No. The single-prime argument was special. For a canonical unitary ideal
I, let A=I intersect R and N=[R:A]. The quotients X=R/A and Y=I/A both have
order N. On a fractional coset of additive order D, the scalar norm gives a
character of exact order D. Its target fiber therefore contains N/D possible
membership defects. Only when D=N does integral energy alone select the
required ideal. At one prime, several conjugate pairs or higher residue degree
leave additional syndromes. The peer and proof auditor checked this distinction
with actual coefficient calculations and finite character controls.
[Proof and controls](UNITARY_MULTIPOLE_GATE_AUDIT.md).

**Root: Can retaining those syndromes still batch all physical vectors?**
Yes. Center a coset representative as a/D. Its coordinate increments have
nonnegative integer cost D*u^2+2*a_j*u. Store cost and the full class in X,
adding multiplicities of equal states. At each cost at most N/D syndromes
occur, so every coordinate layer has at most N(B+1) states through energy B.
This computes every theta coefficient through B and a witness at every
nonempty grade, without listing the contributing coefficient vectors.

**Peer challenge: Do scalar orbits remain free for imprimitive labels?**
They do. Every nontrivial difference zeta^j-1 has only dyadic prime support,
whereas N is odd. It acts invertibly on the quotient. Thus every nonzero
coset has exactly 2n scalar rotations, including mixed primes and prime
powers. Processing one representative per orbit gives total transfer work

    O((N^2+nN)(B+1)(1+sqrt(B)))

in group/arithmetic operations, with polynomial written-bit overhead.
Taking B=n reaches the global minimum for these integral unimodular inputs.
The unoptimized statement also extends to rationally embedded ordinary
integral unimodular lattices. At even index its character fibers are at most
twice as large, and both zero-cost choices at a half-integer center must be
retained. This extension assumes the rational Euclidean embedding is supplied.

**Root: Does this require factoring the ideal or supplying a favorable chart?**
The new implementation receives only a rational coefficient-basis matrix and
the cap. HNF constructs I+R; duality gives I intersect R; further integer
basis operations construct both quotients, the scalar permutation, and the
coordinate transitions. It validates the integral Gram, unimodularity, and
integral scalar action. Every returned physical witness is solved back into
the original supplied basis and checked there exactly.
[Implementation, protocols and records](generic-unitary-theta/README.md).

The five frozen cases all passed:

| Input | Acquired N | Theta prefix | Whole-case seconds |
| --- | ---: | --- | ---: |
| Degree 32 nonprincipal ideal | 193 | 1,0,0,1024,73152 | 0.267 |
| Same ideal, sheared entries up to 304 bits | 193 | 1,0,0,1024,73152 | 0.254 |
| Degree 4, two rational primes | 697 | 1,8,24 | 0.232 |
| Degree 4, two pairs at one prime | 289 | 1,8,24 | 0.165 |
| Degree 8, residue degree two | 49 | 1,16,112 | 0.129 |

These final-run times include subprocess startup, checkpoint writes, setup,
witness checks and postchecks. The proof auditor found that the original Python
signal alarm could be deferred during a C-library call. The harness now uses
isolated subprocesses with a 30-second kill-and-wait deadline; the earlier fast
successful runs remain archived. Every coefficient, witness and transfer-work
count agrees between the two complete runs. The degree-32 runs each
attempted 111,308 transitions, including 54,107 cap rejects. A separate
[ordinary-lattice enumeration](../../../code/research-audits/global-unconditional-audit-2026-12-06/generic-unitary-theta/independent_results.json)
checked all 195 points in the three tiny balls and every saved witness without
importing the new solver. The large case was compared after computation with
the previously independently verified prefix. This is finite evidence for the
implementation, not a growing-dimension benchmark.

The API still assumes canonical coefficient coordinates. It does not implement
their acquisition from arbitrary (G,J), arbitrary determinant and metric, or
higher ring rank. Most importantly, N is numerical: its logarithm is controlled
by the input length, but N itself can be enormous.

**Root: Could a better scalar chart always make N small?**
No. Every such chart has I'=A'/bar(A'), with Norm(A')=N. Existing ideal-count
bounds therefore count all classes that can admit any small-index chart.
Combining them with the existing relative class-number estimate shows that,
for every fixed epsilon>0, almost all ordinary unitary classes require
N>n^((1/4-epsilon)n) in every norm-one scalar chart. This is an application of
the source's estimates to the new DP parameter, not a new class-number theorem.
Exact finite inequalities show that, at degree 128, more than 99% of classes
admit no such chart with N<=161,629,150. At degree 4096 the corresponding
convenient threshold is 2^3431.
[Proof, finite thresholds and scope](unitary-index-coverage/README.md).

**Peer challenge: Could we enumerate only the occupied cosets?**
The cheap centered baseline is always at most n/4, so it rejects no coset at
the guaranteed cap n. Exact positive occupancy itself decides the threshold
problem. Furthermore an easy principal family already has exponentially many
occupied cosets at cap n/8 in its written chart; norm-one transport immediately
solves that family, so this is an output-size limitation rather than hardness.
The small-index class count separately shows why principal transport cannot
uniformly repair the explicit quotient strategy. Neither argument proves a
large first-shell output on the same typical classes. A one-minimum algorithm
need not list occupied cosets or compute a complete theta prefix.
[Exact distinctions and the missing joint operation](OCCUPIED_COSET_COMPRESSION_GAP.md).

## A practical joint computation

**Root: Can the extra syndromes improve the existing two-factor example?**
Yes. On the degree-64 quartet at prime 257, the integral cosets require two
mod-257 syndromes, or one mod-257^2 syndrome for the squared-prime product.
An exact coordinate DP replaces the original zero-coset search while retaining
the original fractional enumeration. All archived theta and integral
coefficients agree, and the three minimum witnesses were checked independently.

| Ideal | Squared minimum | Signed minimum count |
| --- | ---: | ---: |
| UF | 3 | 2,048 |
| UE | 5 | 9,344 |
| UF UE | 4 | 256 |

The three-case executable took 0.956 seconds wall time, excluding 1.653 seconds
compilation. It replaces 275,523,459 zero-coset DFS nodes. Accounting includes
86,597,640 attempted DP transitions and 443,205 retained fractional nodes;
the fractional routine also records its rejected children. The earlier
11.94-second source run performed additional profile work, so it is not used
as a matched speedup denominator.
[Frozen implementation and complete accounting](unitary-two-pole-hybrid/README.md).
The [independent review](unitary-two-pole-hybrid/INDEPENDENT_REVIEW.md) additionally
verified the three intersection ideals in PARI and checked 288 packed-witness
controls. Its own checker setup failures are retained separately.

## Can the large quotient be aggregated without visiting it?

**Peer: Some arithmetic summaries can.** The first two moments of the centered
baseline reduce to fixed-degree weighted floor sums and Euclidean reciprocity.
They cost polynomial time in n and log(p), with no scan of the prime field.
For n=128 and p=4,294,968,833, exact moments certify that at least 16,368,022 of
the 16,777,222 scalar orbits have centered baseline at most 16. This calculation
takes about 1.42 seconds in its original record. It computes useful aggregate
information, but does not extract the integer-energy coefficients or identify
a shortest vector. [Derivation and code](LARGE_PRIME_THETA_AGGREGATION_AUDIT.md).

**Root: Could coordinate windows or identical-response caching finish it?**
The coordinate wrap events admit succinct rank/select descriptions. Expanding
all contiguous constant-floor intervals would nevertheless require over two
billion intervals on this same written input. At least 4,846,754 affordable
orbits have distinct truncated raw cost responses. Those facts exclude the
specified literal expansion and equality cache, not arbitrary arithmetic
aggregation after the final norm gate. The root independently checked the
moments, bounds and event formulas, and retained a missing protocol control as
an explicit discrepancy. [Independent review](THETA_AGGREGATES_ROOT_REVIEW.md).

**Root: Can quantum projection remove this cost directly?**
The assessed warm-Gaussian preparation-and-projection routine accepts with
probability of order 1/p, even if preparation is free. Ordinary amplitude
amplification therefore needs order sqrt(p) calls for that routine. The
uniform modular-trace estimator likewise has relative variance of order at
least p. These are bounds for those operations, not quantum lower bounds for
the problem. Cold origin-dominated acceptance does not itself give useful
nonzero output.

For this theta approach, what remains missing even on the supplied single-prime
family is exact joint coefficient extraction in exp(polylog n)*poly(log p)
time, together with conditional counts sufficient to recover a witness.
Another exact-SVP algorithm could avoid that full prefix and those queries.
A short modular-form
description of the final theta series does not currently acquire its
coefficients. Low-degree moments do not supply them either.

## Global factor construction retains a joint optimization problem

The newer [deterministic half-field factor theorem](../dyadic-single-row/DETERMINISTIC_HALF_FIELD_FACTORS.md)
does acquire factors and scalar transport for every written ideal in polynomial
time, with arbitrary metric transport and fixed-rank coordinatewise extension.
This is substantive global preprocessing. Its mixed tensor problem keeps the
original integer dimension; restricting to a half-field doubles ring rank.
The other CM half-field has no proper CM subfield, so simply repeating the
same two-factor step does not give degree-halving recursion.

**Root: Would the complete theta series of both factors suffice?**
No. A quarter-field automorphism and duplicated guard packets modify the
existing coupling family so that the two row factors are isometric, the column
factor is identical, and the two products have minima whose ratio tends to
infinity. The peer and proof auditor checked the full ideal action, inherited
metrics, containments and bounded-energy Vandermonde argument. The prime and
norm bounds used are unconditional. Thus even the two separate unmarked
isometry types lose necessary information about their relative field marking.
[Construction](IDENTICAL_FACTOR_THETA_DIFFERENT_MINIMA.md) and
[independent proof check](IDENTICAL_FACTOR_THETA_INDEPENDENT_AUDIT.md).

This does not obstruct a joint marked algorithm. Indeed the source's coupling
family already has a quantum quasipolynomial solver under its known-envelope
promise. That promise does not cover arbitrary classes. The exact joint DP
above also demonstrates that factor-summary obstructions should not be
mistaken for computational impossibility.

## A rediscovered branch is credited to its existing proof

The root proposed, and both proof reviewers independently confirmed, that a
canonical unitary ideal with a vector of squared norm two must also have one
of squared norm one. The peer then found that [SMALL_ENERGY.md](../../SMALL_ENERGY.md)
already proves a stronger result: every integral rank-one input of minimum at
most two is R-isometric to ((pi^s),q0), with 0<=s<=n/2. Its determinant is
4^s, so unimodularity immediately forces s=0.

We reviewed the ADE component argument, the dyadic overlattice step and the
prescribed-generator recognition. The cited
[Lenstra–Silverberg theorem](https://arxiv.org/html/1706.07373v3#S1.Thmtheorem3)
does give deterministic polynomial-time recovery under the ideal identity
explicitly checked in the source. Thus the source supplies unconditional
low-grade mathematical coverage, including arbitrary rank-one metrics. The
repository does not implement that general prescribed-generator algorithm;
its finite enumeration checks are not a substitute for it. Our independent
argument is a confirmation, not a new result or coverage claim. Larger
energies and fixed ring rank above one remain outside this classification.
[Independent corollary and recognition audit](NO_CANONICAL_UNITARY_NORM_TWO.md).

The unresolved target remains a priced global operation for arbitrary input
class and invariant metric, returning a minimum vector. The broader numerical-
index algorithm, practical improvements, and limitations on particular
representations are retained as audit results; none is counted as completion.

The final [root verification](../../../code/research-audits/global-unconditional-audit-2026-12-06/global_unitary_root_verification.json) checked
26 frozen hashes, parsed 15 Python sources, checked 122 local links across
23 documents, independently verified 16 exact index thresholds, and compared
all five final generic results with the independently checked run. The source
files and original benchmark records were preserved. This verification does
not replace the mathematical reviews or claim a whole-repository formal proof.
