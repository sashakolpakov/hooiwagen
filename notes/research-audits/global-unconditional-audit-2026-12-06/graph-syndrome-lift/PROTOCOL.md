# Frozen sparse-support/mod-four readout

Use exactly original case2 from the arithmetic-rounded-products panel, copying
only id,n,G,J and its saved verified metric basis U. No earlier graph minimum,
flag, H, Q, shortest word or optimizer answer is supplied. The separate old
outcomes remain immutable. Source review and an independent checker precede
the manifest and the one authorized run. No new arithmetic has run at the time
of this protocol's preparation.

The complete mathematical coverage argument is in [PROPOSAL.md](PROPOSAL.md).
The mod-four sign identity is inherited from
[HIDDEN_QUATERNARY_DECODING](../../../HIDDEN_QUATERNARY_DECODING.md), not a new
theorem. Existing [uniform graph code](../../../../code/experiments/uniform_ring_graph.py)
enumerates finite-ring words; [the numerical-energy SA result](../SPARSE_ENERGY_SA_BOUND.md)
already accounts for bounded sparse physical support. The new implemented
composition is input recognition, complete support joining, simultaneous
sign-lift certificates and an exact minimum readout on this unresolved input.

## Fixed constructor and acquisition

Validate integral positive G, integral unimodular U, and the standard supplied
dyadic marking. The initial word is the first minimum-energy U column. Enumerate
support sizes1,2,3 in increasing order, subsets lexicographically, first sign+1,
remaining signs in {-1,+1} product order. Record every proposal in the exact
energy histogram and every improving original-coordinate witness. This is
2,496 proposals, with the global sign quotient only. Do not rerun LLL or add
new hypotheses after observing outcomes.

Recover Q and H from the original Gram blocks. Require Q=4, integer H and the
exact identity M^T M=G for M=[[I,0],[H,4I]], with scalar-action intertwining.
If recognition fails, return UNKNOWN with its valid incumbent. Set the fixed
prefix cap K=min(current incumbent-1,5) only after all sparse proposals.

For each weight w<=K, table unrestricted subsets of ALL16 physical positions
of sizes floor(w/2),ceil(w/2), using their binary A=[-H,I] syndromes. These
halves are not fixed coordinate halves. Equal-syndrome joins require every
left index to precede every right index; this is the unique sorted partition
of each support. Count all table entries, XORs, matched pairs, ordering rejects
and accepted supports. Record the last completely acquired weight on any exit.

Acquire all contexts (energy,support,even-index), sorting by that tuple. Empty
parity has one even±2 and energy4; nonempty parity has all odd entries±1 and
optionally one even±2 outside the support, if energy permits. The origin is
never a context. Positive2 represents either even sign for existence modulo4
and energy. Exact GF2 elimination returns one simultaneous odd-sign assignment
or a left-null obstruction. Check each successful physical word in original
coordinates. Finish ALL contexts through the selected cap even after a smaller
word is found. Do not claim to enumerate all shortest words.

If a complete context scan finds a word at E<=K, all smaller energies are
covered, so the least verified word is an exact minimum. If no context succeeds,
the lower bound is K+1; certify only if an attained incumbent reaches it.
Otherwise return UNKNOWN. Every resource interruption returns UNKNOWN and the
last verified word, without using an incomplete coverage prefix as a full
exclusion.

## Budgets and records

Producer20 seconds; independent checker30 seconds; whole wrapper60 seconds.
These process limits include startup/imports. The top-level wrapper interpreter
startup is not separately measured. Input copy/seal and reused original metric
preparation are measured/reported separately. At most100,000 matching-pair
entries and100,000 lift-context entries; limit+1 is an attempted entry that
triggers a budget exit before processing. No parameter or timeout adjustment.

Atomic checkpoints retain the exact completed support-weight prefix and
completed context prefix, plus pending attempt counters. Preserve every failure,
exception, timeout and process output. Final artifacts are exclusive. The
independent checker receives the copied input and saved output, never imports
the producer, and does not rerun any earlier optimizer/checker main.

Independent coverage uses all256 systematic binary graph codewords, rather
than the meet-in-middle join. Independently verify sparse proposal energies,
all support/context coverage, every left-null identity, each original witness,
minimum composition and counters. Corrupt support coverage, lift obstruction,
and original witness must be rejected. Source/result/input bindings and any
missing or malformed record remain visible; verification failure is PARTIAL.

This bounded operation has an exponent controlled by numerical energy. It does
not establish a uniformly small threshold, an arbitrary-metric chart, or an
unrestricted QP SVP algorithm. The degree16 failure is not rerun in this panel.
