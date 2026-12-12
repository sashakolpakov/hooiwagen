# Input-only orthogonal-sum readout

The single frozen run passed independent verification in **12.240167 seconds**,
including the checker. The new processor certified minimum **3** for the
degree 16 finite-index direct sum and both degree 32 nonfree direct sums. The
other five inputs exhausted the fixed projector schedule and returned UNKNOWN.
No timeout, process failure or certificate rejection occurred.

This is an optional decomposition branch. It is not a replacement for the
earlier product processor: its UNKNOWN on a previously solved input does not
invalidate that earlier certificate. All old sources and outcomes are unchanged.
The dense degree8 and coupled degree 16 graph inputs remain unresolved here.

## Acquisition and scope

The solver received only each original integral G,J,n and a previously
computed, verified unimodular metric basis U. It received no chart, old product
flag, ideal-class label, child, minimum, canonical embedding, spectral factor
or archived shortest word. Reusing U and its original preparation cost was
declared before execution.

For each U column w, the solver forms its scalar orbit V and the exact metric
projector V(VᵀGV)⁻¹VᵀG. The first integral projector yields an orthogonal
decomposition of the **whole integer lattice**. HNF image bases and a checked
unimodular concatenation certify both saturation and index one. Failed
projectors are recorded; the solver never selects a split using child outcomes.

Each child preserves the shortest nonzero projected U column, divides its
integer coordinates by their gcd, and completes that primitive vector to an
integer basis by exact Bezout operations. Dividing the child Gram by the gcd
of **all its entries** makes the existing bounded recognizer reusable on scaled
summands. Every answer and lower bound is rescaled to the original parent.

The inexpensive unary determinant/energy-grid bound is inherited from
[the earlier orbit certificate](../INCREMENTAL_ENERGY_AND_ORBIT_CERTIFICATES.md).
Unresolved children call the pinned
[sparse-factor unary recognizer](../sparse-factor-unary-theta/README.md) once:
K ≤ 3, first factor, and numerical intersection index at most 512. These are new
calls on newly acquired child matrices. The solver does not read old recognizer
outputs. A complete original-coordinate witness and both child lower bounds
are necessary for a parent EXACT result.

An integral projector need not occur in any written basis direction. A genuine
split can also have children beyond the bounded recognizer's scope. Neither
limitation is removed by this experiment; no global QP claim follows.

## Every fixed input

Times below are complete parent worker processes, including their child calls.
The energy in an UNKNOWN row is a verified incumbent, not a proved minimum.

| Input | Ring degree | Projectors | Result | Energy | Seconds |
|---|---:|---:|---|---:|---:|
| Graph regression Q4 | 4 | 8, all rejected | UNKNOWN | 6 | 0.323918 |
| Coupled free module | 8 | 16, all rejected | UNKNOWN | 2 | 0.183437 |
| Dense graph Q4 | 8 | 16, all rejected | UNKNOWN | 6 | 0.178656 |
| Coupled graph Q8 | 16 | 32, all rejected | UNKNOWN | 48 | 0.364377 |
| Finite-index P17 input | 8 | 16, all rejected | UNKNOWN | 2 | 0.178012 |
| P97 ⊕ R, second metric 4q0 | 16 | 1, integral | EXACT | 3 | 0.429230 |
| U193 ⊕ R, second metric 8q0 | 32 | 1, integral | EXACT | 3 | 1.000487 |
| U193 ⊕ U193 | 32 | 1, integral | EXACT | 3 | 1.380696 |

For the three successful parents, the **first** U column gave the split.
The normalized child contents were respectively (1,4), (1,8), and (1,1).
The scaled free children had immediate lower bounds 4 and 8. The P97 child
required 18 spectral proposals and a complete 512-word coefficient prefix,
giving theta[0..2]=[1,0,0]. Each of the three U193 child calls independently
acquired a canonical embedding after 142 proposals, with numerical index 193
and theta[0..2]=[1,0,0]. The independent checker visited all 193 denominator
cosets in each such call.

U193 here means the fractional unitary ideal P193/bar(P193), with verified
integral determinant-one canonical Gram; it is not the integral prime ideal
P193. Its historical nonfree label is only fixture provenance. The processor's
proof uses its newly acquired matrices and embedding, not a class certificate.

## Accounting and verification

The frontend completed 91 projector attempts: 88 rejected and 3 selected. It
performed 6 image HNFs, 320 projected-column energy evaluations, 6 primitive
completions with 2 Euclidean divisions, 6 content normalizations, and 4 unary
calls. Its largest observed rational numerator/denominator had 50 bits; that
measurement does not count the backend's arithmetic. There were 444 spectral
proposals in total. The P97 coefficient-prefix test visited 512 signed words;
the three theta transfers processed 16,602 states and 49,806 transitions in
total. Native library operations are not presented as unit-cost bit complexity.

| Timing scope | Seconds |
|---|---:|
| Whole new wrapper, including checker | 12.240167 |
| All parent worker processes | 4.038813 |
| Parent internal work, including child subprocesses | 2.672763 |
| Independent checker process | 7.990412 |
| Independent checker internal work | 7.843964 |
| New input copy and sealing | 0.086724 |
| Reused original metric preparation | 0.435211 |

Parent startup/import costs are included in worker-process times; child startup
is included in parent internal work. Top-level wrapper interpreter startup is
not separately measured. New wrapper+seal+the precisely identified inherited
metric preparation is 12.762102 seconds. A more conservative envelope replacing
that preparation by the full old worker processes 18.914416 seconds and old
fixture/seal 0.292569 seconds is 31.533876 seconds. Those inherited quantities
overlap: do not add metric preparation to the full old-worker envelope.

The independent checker reconstructs the original public inputs and every
projector through the first success; verifies unimodular images, primitive
completion, content, lower bounds and original-coordinate words; and replays
the new bounded unary certificates using an independent library. Corrupted
projector denominators, primitive completions and scaled bounds were rejected.
All 37 sealed hashes remained unchanged. PASS certifies saved arithmetic and
record bindings; it does not turn the five UNKNOWN rows into solved cases.

## Artifacts

- [Frozen protocol](PROTOCOL.md), [design](PROPOSAL.md), [manifest](../../../../code/research-audits/global-unconditional-audit-2026-12-06/orthogonal-sum-readout/freeze.json),
  [copied inputs](../../../../code/research-audits/global-unconditional-audit-2026-12-06/orthogonal-sum-readout/panel.json), [solver](../../../../code/research-audits/global-unconditional-audit-2026-12-06/orthogonal-sum-readout/solver.py).
- [Every case and process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/orthogonal-sum-readout/run/results.json),
  [whole-process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/orthogonal-sum-readout/run/process.json),
  [independent results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/orthogonal-sum-readout/run/independent_results.json).
- [Independent source/post-run review](INDEPENDENT_REVIEW.md).

SHA256 bindings:

```
freeze.json                 41d9b6752c9bfc7901cd1ec39d4f3cdcf92ce4047726d1e5b08b51d5ebf1dc31
panel.json                  7646e82ad7b6e0d4ac87f0becf4a83f8d3612e1cf1c7dac00e3c1891fd340d26
run/results.json            062ac6c609e45925fdb9fe2a714bfb025af8b26bf27a231d56a5591fb8724ff8
run/independent_results.json b68d9b64ac67caad785432fc611bc8a0f2e3ae6562789e8342296319b8e77e79
```
