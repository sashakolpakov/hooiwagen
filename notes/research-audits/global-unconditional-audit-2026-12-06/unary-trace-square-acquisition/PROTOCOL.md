# Fixed unary trace-square acquisition protocol

Pre-execution. No fixture arithmetic, producer, checker, or probe has run.
The root approved implementation preparation for the two main cases and
four controls below. A complete static source review by root, implementer,
and independent auditor is required before one seal and one run. Never
retry, retune, or modify earlier frozen records.

The mathematical design and credited antecedents are in
[PROPOSAL.md](PROPOSAL.md). This document fixes choices left open there.
The symmetry readout also credits
[EXPANDED_CONDUCTOR_SUBLINES.md](../../../EXPANDED_CONDUCTOR_SUBLINES.md).

## Inputs and schedule

Read only the immutable `sparse-factor-unary-theta/panel.json`, selecting
`saved-unary-4` and `saved-unary-6` by identifier. Copy the former's G,J
and cap6. For the latter replace G by `G*(3I+J+J^-1)`, preserve J, and
derive cap `g*floor((U-1)/g)` from its least diagonal U and energy grid g.
Only id,G,J,cap enter the solver. Source labels, class evidence, old
answers, words, profiles and canonical embeddings are provenance only.

Use fixed cyclic seed e0, rational even/odd orbit chart, bank
`(x²+w*y², x*y)`, every original basis/pair-sum value, and all field
rotations. Expected source sizes are 36/528 values, 144/8448 columns,
32/512 bilinear-dual constraints and coefficient ranks 8/32.
HNF batches contain at most128 new columns. Preserve exact image
indices; never saturate the value module.

One exact coefficient Gram-LLL per main input: delta3/4, nearest ties
upward, descending size reduction, 20,000 processed iterations and
10-second soft stage limit. Its transform is always checked; stopped
output is a partial unimodular basis, not a reduced basis. The outer
case limit may still interrupt an arithmetic operation, preserving the
last atomic checkpoint. Test all8/32 output rows unless the case cap
interrupts them. No candidate-dependent extra bank or chart is allowed.

Acquire each full value ideal, exact norm score, and all pass/fail rows.
Two independent passing rows exclude. Otherwise read out the first
passing ray, using complete tower square roots, and acquire both
original saturated children. A nonsquare excludes; no passing row is
UNKNOWN unless the independent original determinant/grid bound already
matches its witness.

Verify the integer unimodular map induced by J between the paired
children. Only the first child may receive costly search. For the
degree-eight input, if bounds do not already settle the parent, use
one rank-four exact search through the prescribed parent cap: 5 seconds
combined, 100,000 processed nodes, including its coefficient-basis LLL
(at most2 soft seconds and20,000 iterations). The tree uses rational
square completion and exact integer-square-root intervals, with ascending
integer visits. Dynamic incumbent improvements are checkpointed before
any later stop. Only a completed tree strengthens a lower bound; every
found word is checked in the original parent Gram. Transport the result
to the second child through the verified isometry.

The degree-32 input stops at acquired rank-16 children and determinant/
grid bounds plus basis words. No generic child optimizer is hidden.

## Exactly four algebraic controls

1. `M=[2I4;0]`: unrestricted rational parameter lattice `(1/2)Z4`,
   original saturated child `[I4;0]`.
2. In Q(zeta8), quadratic `(t-1)(t-w)`: return both nonaxis roots1,w.
3. In the same field, discriminant w: complete nonsquare decision.
4. Ordinary Gram diag-blocks `[[5,4],[4,5]]`, `[[3,1],[1,3]]`:
   exact minimum2 from initial diagonal incumbent3, independently
   compared with all81 words in `{-1,0,1}^4`, a complete through3 box.
   This control fixes the identity search basis so that the tree itself
   encounters the improving word; it is not a repeated LLL timing test.

These controls never inject a relation or word into either main input.
The checker also rejects three corruptions: value content, a missing
root, and an unsaturated integral-parameter child. Their failed work is
reported separately from primary mathematical checks.

## Costs, durability and verification

Each main producer case has30 seconds, including startup; the four
controls share a separate5-second producer stage. Checker90 seconds;
outer155 seconds. Thus the outer cap can interrupt later stages, which
must retain honest PARTIAL output. Fixture copying/construction and
seal time are reported separately, as are inherited source acquisition
envelopes. No old main, verifier or checker runs or imports.

Use one common process group, atomic exclusive checkpoints, startup-aware
deadlines and no retries. Retain all partial files, logs and failed
stage records. Initial inventory excludes mutable process metadata and
open outer logs; final inventory excludes itself and future outer
records. The outer record binds closed logs. Recorded numeric bit
lengths are output statistics, not claimed peak intermediate memory.

Independent checking reconstructs original coordinates/value modules,
bilinear dual, kernel by distinct diagonal-coordinate contraction,
every LLL update, ideal indices and strict tests. It verifies complete
root transcripts in independent field arithmetic, saturated child
intersections and their J isometry, every original word, and any
completed child tree. A stopped tree is checked as a deterministic
prefix. All failed or missing main records remain explicit.

This tests an input-uniform frontend and a conditional proper-subfield
readout. It supplies no uniform relation-capture theorem, general unary
solver, quantum routine, or unrestricted QP SVP result.
