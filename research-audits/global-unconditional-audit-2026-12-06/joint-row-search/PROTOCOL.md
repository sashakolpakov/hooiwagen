# One frozen joint primitive-row certificate search

Inputs: identity graph n=4,Q=16; prior dense-n8-q16; prior dense-n16-q4. Preserve previous outcomes. Discovery uses only public H,Q,n. The incumbent comes from an LLL column of the full graph, not from a saved minimum or witness.

For each e from zero through n*log2(Q), form the lattice of integer pairs (a,b) satisfying a+bH in pi^e R, pi=1-X. Make one exact-arithmetic FLINT LLL call on its standard basis. Verify determinant 2^e and membership of every returned vector. Take only those basis vectors: no adaptive pair sums or coefficient enumeration. Deduplicate signed simultaneous rotations. Retain rows only after exact unit-ideal primitivity; compute actual image valuations, exact dyadic ideal minima and field-proportionality groups.

Make one CVXPY/CLARABEL semidefinite proposal in nonnegative charges z_i=c_i*d_i, maximizing sum(z_i)-t subject to sum(c_i R_i^T R_i)<=I and each group charge<=t. Use 200 iterations and feasibility/gap tolerances 1e-8. Cap each whole case at 90 seconds. Proposal failure or timeout is not a certificate.

Round nonnegative charges down to denominator 10^6. Try fixed scales 1-10^-8, 1-10^-6, 1-10^-4 and 1-10^-2. Independently verify rational signs, primitivity, image prices, groups and exact PSD. Accept only an exactly verified bound; optimality requires bound>incumbent-1. Retain unsuccessful attempts, candidate counts and an exact trace-only ceiling of the discovered portfolio. No tuning after observing outcomes and no numerical bound accepted as proof.
