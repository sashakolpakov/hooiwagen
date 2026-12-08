# Frozen exact coupled Bellman operation

Fixed before input-copy, compilation or arithmetic execution: one original
case3 input, at most four unsaturated Bellman passes. The
[proposal](PROPOSAL.md) defines the mathematics and limits. Two review changes:
reduce each acquired recurrence numerator modulo Q before its degree test
(retain its integer product too); use Q4 instead of Q2 in the tiny control,
so both residue and previous-coefficient terminal negation are tested.

Input contains original G,J,n,id, previously acquired unimodular U, provenance
and inherited cost. Copy case3 from `../arithmetic-rounded-products/panel.json`
and U from its saved case record. Supply no graph row, recurrence, minimum,
witness, potential or answer. Saved LLL was incomplete; unimodularity suffices.
Reused preparation, old whole-worker and old fixture costs are separate and
overlap, so they are not blindly summed.

## Preparation and fixed schedule

Validate integral positive G, marked action and U. Derive the incumbent from U
and all 20,864 signed support-at-most-three combinations, first sign positive,
lexicographic supports and subsequent signs (-1,+1). Count every candidate,
retain the complete energy histogram, and verify improving original words
before checkpointing. Recover Q,H and the coupled three-square metric from G.
Verify ring marking. Scan odd geometric sums of lengths1,3,...,15; verify unit
determinant and U_t H congruent to V_t modulo Q. Select least
max(degree U_t,degree V_t), tie least length. Valid unsupported presentations
return UNKNOWN; invalid inputs fail. Round strict cap using actual energy
content. Fixed transfer guards: n16,Q8,1<=D<=6,B<=47,B<2Q^2,3<=P<=19,
at most4,980,736 states and potential height<=65,535.

States use little-endian base-Q residues, then p=-X,...,X. Each block starts
with terminal h(-s,-p), processes layers n-1,...,0, restricting x>0 only at
layer0. Integer-ceiling parabola envelopes compute exact values, newer
parabola wins ties. No saturation, terminal pruning, adaptive passes or retry.
Fix E={h1<=B}; stop at first empty-E or min_E(hk-h(k-1))>B certificate. Otherwise
four passes give UNKNOWN. Any reported lower bound is capped at B+1. A minimum
claim additionally requires the original incumbent and energy-grid inference.

## Controls and artifacts

Use all32 parabola data sets from the proposal with full and, when nonempty,
positive-x alphabets (60 controls); compare every query to direct minima.
Tiny block: n4,Q4,D2,X2,U=(1,1,1),V=(1,0,0), nonconstant terminal potential
h(s,pindex)=(7s+3pindex+1) mod11. Compare all80 values with20,000 direct paths.
Separately verify the closed-path inequality on every closed path. Do not
equate free and closed minima. Producer and checker independently run controls.

`config.txt`: n,Q,D,B,X,4, then U[0..D], V[0..D]. Complete potentials are
little-endian uint16 `pass_k.u16`; `pass_k.json` contains extrema, E size, gap,
passing status, envelope counts and elapsed time. Atomic checkpoints retain
partial work. Arrays/records publish by exclusive hard-link; checkpoints by
rename. Interrupted temporary arrays are not proofs. The final inventory hashes
every published array, including orphaned arrays if interrupted before its
metadata; orphaned arrays cannot certify a pass.

The independent checker reconstructs preparation and every completed block
with a separate rational-intersection hull, compares every state, and checks
the twist, eligibility, inference and original witness. Missing/malformed
records remain explicit. No frozen old main runs. Main-instance enumeration
is limited to the declared sparse incumbent hypotheses and transfer states.

## Budgets and accounting

One run only. Both C++ compilations share30 seconds. Producer including startup
and acquisition:45 seconds. Checker including startup/replay:60 seconds.
Aggregate including compilation:150 seconds. Backend soft deadline uses the
remaining43-second producer budget; its parent allows44 seconds including
preparation, leaving publication margin. All deadlines subtract elapsed setup.
Aggregate timeout kills descendant process groups and preserves outputs.

Input-copy/seal is separately timed. Record compilation/startup, acquisition,
each pass, checker and whole process. Count offered parabolas, hull removals,
queries, state updates and completed layers. Every state evaluates P cost and
successor entries; each pass permutes M*P terminal entries. Record preprocessing
entries separately. All failed/partial work is charged. Only AST parsing is
permitted before review/seal; no compilation or arithmetic preflight.

UNKNOWN is a mathematical outcome, distinct from operational PARTIAL/FAIL.
This is a reusable fixed-memory partial readout, not a global QP algorithm.
