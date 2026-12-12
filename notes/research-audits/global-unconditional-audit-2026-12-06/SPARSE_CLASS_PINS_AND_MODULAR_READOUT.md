# Sparse class pins and congruence-preserving readout

The preceding goal turn made progress: three frozen, independently checked
processors and exact certificate compositions resolved six of eight parent
inputs. This continuation keeps the unrestricted goal intact. None of the
operations below establishes arbitrary-input quasipolynomial exact SVP.

## A sparse index family with a proved guarantee

Write the unary allocation problem as Phi(a)=t with
B=product_i{0,...,e_i}. Earlier Fourier acquisition gives the complete
list Delta=ker(Phi) intersect (B-B) at cost
2^O(K^2 log^2(2n)) times polynomial input-bit factors for profile mean K.

The new [target-class audit](TARGET_CLASS_INVERSION_AUDIT.md) combines this
list with the existing unitary height bound. Every nonzero listed
difference has weighted support at least c*n; the total available weight
is at most (n/2)log K. Exact greedy incidence counting therefore selects

    s=O(1+K^2 log K log^2(2n))

prime coordinates hitting every nonzero difference. Enumerating their
values gives a quasipolynomial family at polylogarithmic K. At fixed K,
the older Cohen list sharpens this to O_K(log n) coordinates and
exp(O_K(log^2 n)) tuples. The construction needs no target sample.

Each slice has at most one allocation in each ideal class. If the target
is represented, one tuple is guaranteed to contain its allocation. This
prices sparse guesses, but does not recover the unpinned coordinates:
one slice can contain exponentially many distinct classes. Injectivity
does not supply the normalized determinant or preserved Galois action
required by the existing affine radius decoder.

The complete difference list also gives whole-fiber listing, exact
collision counts, and class-uniform sampling with all rejections charged.
Uniformizing classes removes multiplicity bias without guaranteeing
adequate target probability. Prescribed-class inversion remains explicit.

## Socratic checks that changed the next action

**Root:** Can sparse guesses uniformly remove equivalent allocations?

**Auditor:** Yes: combine height, the complete list and greedy covering.
The resulting injective slices still require target inversion.

**Peer:** Enlarging the relation box for a decoding gap requires clearing
denominators by alpha^d, with Fourier cost controlled by av(alpha^d).
That moment can grow exponentially in d. Arbitrary coordinate pins also
destroy the signed-cycle action used by the known decoder.

**Root:** Can mixed-correlation anchors bypass the class problem?

**Peer:** That operation is already in FOURIER_SQUARE_RECOVERY and
PAIRING_SEARCH. Its general Cauchy bound uses the product of target and
anchor energies. Averaging anchors cannot improve that universal bound
below the best anchor. Profile-dependent cancellation needs its own proof.

**Root:** Do high multiplicities on a few Galois factors give coverage?

**Peer:** The menu is priceable, but its actual Fourier moment is at least
Norm(alpha)^(total multiplicity/n). No new family separating this proposal
from the existing bounded-profile descent was established here.

## The two coupled failures require different repairs

The [new structural check](coupled-graph-structure/README.md), independently
reviewed without rerunning its main, recovers the degree-16 graph and metric
from G,J and a saved verified basis. Its exact volume rules out every
orthogonal two-factor certificate of the declared sharp-reference type
at cap47, irrespective of direction. Energy48 remains an incumbent.

Scanning eight unit geometric sums also acquires an exact short recurrence
that preserves the full congruence. A direct previous-input residue table
has 8^10 states. This is a particular representation's cost, not a lower
bound against compressed tensors or syndrome accumulators. The subsequent
[six-slot transfer](COUPLED_GRAPH_SIX_SLOT_TRANSFER.md) proves an exact
word/path bijection, including negacyclic closure, and removes the y-lift
loop by local minimization. Its full closure cost remains explicit and
large; no coupled-graph decoder was run.

The degree-8 dense graph is now certified by a different repair: recognize
its mod-four graph, acquire all small parity supports and solve all signs
for each support in one GF2 system. The [single frozen run](graph-syndrome-lift/README.md)
returned EXACT minimum 6. All 2,496 sparse basis proposals were charged and
none improved the recomputed incumbent. The support join processed 697
subset entries and 300 syndrome matches; 278 joins were rejected by the
canonical ordering rule. The 22 accepted supports have weights 4 and 5.
All 38 lift contexts, including 16 all-even possibilities, have exact
left-null inconsistency certificates. Thus there is no nonzero word
through energy 5, and the original-coordinate energy-6 word is shortest.

The independent checker instead enumerated all 256 systematic binary
codewords and 496 sign assignments. It verified completeness and every
obstruction, rejected three corruptions, and checked all 15 frozen hashes.
The wrapper took 0.794005 seconds including its 0.492224-second checker
process; new copying/sealing took 0.009099 seconds. Reused preparation is
separate: 0.033351 seconds for the stored metric preparation, inside the
conservative old whole-worker envelope of 1.024754 seconds. The original
whole-panel fixture/sealing time was 0.292569 seconds. Adding the latter
two envelopes and the new wrapper/seal gives 2.120426 seconds; this is a
conservative recorded composition, not a cold rerun. No timeout or error
occurred and no old optimizer/checker main was rerun.

Combining these separate verified branches now covers seven of the eight
original parent inputs. Their old UNKNOWN records remain unchanged. The
degree-16 coupled graph is the remaining unresolved case, and no timing
for a single cold seven-case portfolio is claimed.

The mod-four sign identities and hidden-code results are prior work. The
new practical result is complete input-derived acquisition and readout on
the previously unresolved graph. The requested global theorem remains
unproved: target-class inversion on the sparse slices, unrestricted energy,
and arbitrary higher-rank realization have not acquired uniform bounds.

The final [read-only root verification](../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse_class_readout_verification.json)
passed: 15 frozen hashes, both original-coordinate witnesses, all 22 parity
supports and 38 left-null obstructions, 9 Python sources, and 160 local
links across 12 documents. It neither imported a producer nor reran an
optimizer or earlier checker. These finite checks do not certify the
unrestricted complexity assertion, which remains unproved.
