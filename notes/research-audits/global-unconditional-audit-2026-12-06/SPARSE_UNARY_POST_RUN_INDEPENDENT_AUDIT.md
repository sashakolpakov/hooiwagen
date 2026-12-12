# Independent post-run audit of sparse unary recognition

This is a read-only review of the one frozen
[sparse-factor-unary-theta](sparse-factor-unary-theta/README.md) run. No
solver, fixture, checker or experiment was rerun. The independent checker
was written before the freeze and imports neither the producer nor its
pinned theta backend.

All 20 hashes in `freeze.json` were recomputed after completion and agree.
The aggregate process completed with return code zero in 1.948142 seconds;
the recorded independent check took 0.429460 seconds. All eight workers
completed, and no interrupted or failed process is hidden by a surviving
result. The result is PASS as a verification panel, with six exact answers
and two explicitly retained UNKNOWN answers.

The degree-32 saved unary child was supplied only as `(G,J)`. Its public
least-diagonal word has energy three. The fixed phase-normalized spectral
search first found `1-zeta^2+zeta^8` after 142 attempts. The independent
checker exhausted all 39,680 signed coefficient words of norm three,
including all phases, and found 128 matching factors. It verified the
acquired rational basis identities and reconstructed the intersection
lattice by integer congruences, rather than the producer's basis routine.

The independent theta calculation processed all 193 denominator cosets
without scalar-orbit grouping. Of these, 192 already fail the continuous
coefficient baseline. The full syndrome transfer recorded 5,534 states
and 27,670 transitions and obtained `[1,0,0]` through energy two. Together
with the original-coordinate energy-three witness, this proves minimum
three without the archived minimum, class order, ideal basis or short word
as input.

The degree-16 child independently passes a different complete branch: its
acquired canonical basis is integral, and all 512 nonzero signed physical
coefficient words through energy two fail exact membership. The recorded
prefix is again `[1,0,0]`, proving minimum three. The remaining successful
cases are the saved degree-eight local-norm-obstruction child, both growing-
degree local-obstruction controls, and Gaussian `I2`. The degree-eight child
with seed energy seven and Gaussian `3I2` remain UNKNOWN under this fixed
protocol.

Corruption checks reject changed factors, embeddings, prefixes and zero
witnesses; an invalid scalar action is also rejected. Source binding was
checked independently for all eight inputs. The detailed immutable evidence
is in [independent_results.json](../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/run/independent_results.json)
and [process.json](../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/run/process.json).

This is a new input-derived certificate for the previously stalled unary
children, not an unrestricted solver. Sparse factor acquisition still costs
`n^{O(K)}` and may decline, while the nonintegral unitary transfer is priced
in its numerical intersection index. Neither parameter has a uniform
quasipolynomial bound for the original target.
