# Frozen degree-64 joint-syndrome hybrid comparison

Use the existing public quartet n=64, p=257, roots 9,248,200,57. Run exactly
the three published nontrivial corners: UF through grade 4, UE through grade 5,
and UF*UE=(P9/P200)^2 through grade 4. Keep all signed vectors and the origin.
Input comes from the ideals, without supplied short vectors or minima.

Copy the source replay into this new directory for provenance. Preserve every
file under dyadic-single-row/half-class-coupling-replay. Retain its complete
fractional-coset orbit acquisition and DFS in the isolated implementation.
Replace only the zero-coset coefficient-vector DFS with exact integer counting
by coordinate, energy and full positive-site syndrome. UF/UE use two mod-257
syndromes; the double-pole product uses one mod-257^2 syndrome at the lifted
positive root. Use exact 64-bit counts with checked bounds/overflow. Recover
one minimum witness during the counting computation, price its work, and
verify exact energy plus all defining ideal valuations before reporting it.

The output covers theta coefficients, their integral parts, minimum and one
witness. It does not replace the source's prescribed-Hermitian-value tests.
Compare every coefficient and integral coefficient through the same caps to
the archived check.out, including signed minimum counts. Also compare acquired
cosets/centered-bound passes and derive the expected fractional DFS counts by
subtracting the ordinary integer-ball cardinality from the archived node count.

Record preprocessing, DP and fractional DFS times; whole subprocess wall time;
all residue IDs inspected, orbit marks, centered-coordinate evaluations,
syndrome evaluations, DP cells scanned and cleared, active states, all candidate
transitions including energy rejects, count updates and state creations,
fractional DFS nodes and attempted/rejected children. Include witness storage
and verification. No p^4 amplitude loop or large-prime experiment is allowed.

Freeze protocol, implementation, archived source/output and comparison runner
before compilation or execution. Compile with clang++ -O3 -std=c++17; compilation
time is recorded separately and excluded from the 30-second whole-process cap
on the three-case executable. Do not rerun the archived full vector enumeration.
All failures/timeouts are retained. The old 11.94-second consolidated replay
also included the R corner and profile tests, so it is contextual historical
timing, not a matched speedup denominator for this narrower output task.

This is an exact bounded joint-product optimization experiment. Its tables
have numerical ideal-index dependence; no quasipolynomial claim is proposed.
