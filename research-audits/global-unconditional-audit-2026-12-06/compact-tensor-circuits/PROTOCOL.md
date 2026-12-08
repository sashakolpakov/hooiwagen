# Frozen construction and verification control

Purpose: construct high-degree exact equality-ideal proofs in shared circuit
form, and check their local algebraic derivations without expanding all Boolean
monomials. This is the cardinality family in
[the proof note](../COMPACT_TENSOR_PROOF_CIRCUITS.md), not a marked-SVP solver.

The fixed sizes are m = 3, 15, 63, 127. Constraints are y_i^2-y_i=0 and
sum_i y_i=m/2. Every size is odd, so the system is infeasible.

One execution has a 30-second aggregate wall limit, including construction,
serialization, deterministic verification, small expanded controls, and a
corrupted-certificate rejection. Preserve partial results and process errors;
do not rerun to replace a timeout. Freeze the builder, checker, runner and this
protocol before execution. Record all source hashes, gate counts, formal degree,
constant bit sizes, serialized bytes and elapsed times. No numerical optimization
or Boolean assignment search is part of construction.

The independent checker must not import the builder. It verifies every local
gate relation in the shared ideal derivation and the divided-difference
normalization. A full coefficient expansion at m=3 and a separately built m=5
control checks the final identity as an additional small-case check. Those
expansions are not the high-degree verification algorithm. Corrupting a local
transcript reference must be detected.

Passing this control establishes constructive compactness for the specified
Boolean cardinality family only. It supplies no uniform circuit-size bound or
certificate-finding algorithm for arbitrary marked lattice inputs.
