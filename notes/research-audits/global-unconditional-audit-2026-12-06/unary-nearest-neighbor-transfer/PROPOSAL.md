# Nearest-neighbor transfer from a saved unitary embedding

**Source preparation approved; execution not authorized.** No new source import,
fixture, arithmetic probe, compilation, seal or execution is authorized. This is a separate operation; every older run remains
frozen. The [fixed protocol](PROTOCOL.md) makes the proposed inputs, certificate,
controls and budgets concrete for review.

The degree-32 perturbed unary metric is now analytically bounded by 7–9. The
completed index-four experiment acquired four distinct rays from all 36 offers,
and all four exact sharp gates refused. The proposed operation instead preserves
the verified nearest-neighbor coupling in canonical coordinates. It uses the
saved rational unitary embedding, not another covector dictionary or an archived
short word. The complete recurrence and proof are in
[NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md](../NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md).

The main supplied artifacts are the acquired embedding B from
[saved unary case 3](../../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/run/case_3.json) and original G',J
from [the perturbed input](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/case_1.json).
Fresh preparation must verify B^T B=G0, BJ=TB and
G'=B^T(3I+T+T^T)B. No earlier theta coefficients or minimum are decoder inputs.
The original basis supplies the upper bound 9. This proves a global minimum
lies in the canonical physical box [-3,3]^32 because q'(y)>=||y||^2.

Acquire M=I intersect Z^32, I=B Z^32, by dual sum:

    K=I*+Z^32=<columns of B^-T and I32>_Z,   H=K^-T.

The full rational image HNF retains finite index; primitive saturation would be
wrong. Verify H integral, B^-1 H integral and both intersection indices 193.
One row of 193 H^-1 supplies a complete syndrome modulo 193. The first
nonintegral column of B generates I/M. The action of T on that generator is
acquired from its first fractional coordinate and then verified in M. It has
order 64, so zero plus three nonzero quotient orbits suffice. Every orbit and
all first-coordinate choices are processed; no representative is supplied.

For each coset representative and first digit, dynamic programming retains the
syndrome, last digit and nonzero flag. It processes the exact coupled energy,
with the final negative wrap term and no partial-energy pruning. Full layer
costs and attained predecessors give a certificate checked by every transition
inequality and predecessor equality. The checker does not run another optimizer.
Only a complete schedule can establish an exact global minimum. Every candidate
word is mapped through B^-1 and checked in the original G'.

The three fixed controls have index 1, 5 and 17 and original minima 3. Their
original-coordinate boxes contain respectively 2401, 49 and 2401 points for a
separate exhaustive reference. Four fixed corruptions test syndrome, quotient
coverage, closing energy and exclusion of the zero word.

A compiled producer and a separately written compiled certificate checker keep
the numerical transfer modest: the structural bound for all four cases is
17,103,352 transition offers per traversal and 2,443,336 cost/predecessor cells.
Twelve-byte cells require at most 29,320,032 bytes, below the proposed 32 MiB
certificate-table limit. Neither count is an observed workload. Proposed run
caps are preparation 10s, compilation 15s, producer 30s, original-word readout 5s,
checker including its compilation 60s, and 130s overall. Constructor/seal gets a
separate 10s envelope, for a maximum 140s allocation if later authorized.

This method is polynomial in the **numerical** prime intersection index and
coordinate alphabet, conditional on the verified rational embedding and this
specific local metric. It is not polynomial in log(index), does not acquire an
arbitrary canonical embedding, and is not evidence of a global QP algorithm.
All inherited acquisition and unsuccessful earlier experiments remain charged
separately. The point of the test is a reusable exact coupled-metric certificate
operation, not a prediction of a new minimum or runtime.
