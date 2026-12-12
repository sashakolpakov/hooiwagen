# Fixed normalized-input acquisition protocol

Pre-execution status: no constructor, optimizer or checker arithmetic has run. Review sources and
checker, then seal once with `freeze.py` and execute once with `run_once.py`.
Previous frozen optimizer scripts are never invoked and old records are never
overwritten. The [proposal](PROPOSAL.md) fixes the mathematics and inputs.

The new panel copies the four old `G,J,B` values exactly; per-case fields are
only `id,gram,action,cap`. Provenance and old outcomes are separate from solver
inputs. Order is native anisotropy, its dense chart, archived dense graph,
isotropic. Caps remain `1,1,5,4`. No RNG or outcome-driven tuning.

## Fixed operations

1. Exact ordinary Gram-LLL on `G`: delta `3/4`, ties up, descending size
   reduction, 20,000 processed-iteration limit. Verify unimodular `U` and
   `G'=U^TGU,J'=U^-1JU`. A partial basis is valid but is not called reduced.
2. On the normalized input call pinned absolute-bank core functions: the
   first-orbit chart, 25 primitive norm quartics, full image HNF, one exact
   Gram-LLL, three reference comparisons and existing SOS/family readout.
   No archived runner or artifact-writing main is called.
3. On the same chart construct all three Gaussian quadratics of
   `Norm_(E/Q(i))(z1-Z*z2)`. Clear denominators across real and imaginary
   physical coefficients and divide by their common integer gcd. Save the
   positive rational scalings; perform no further Gaussian divisor search.
   Acquire kernels at `Z=0,1,2`, invert the exact Vandermonde, and realify as
   `[[Re Gamma,Im Gamma],[-Im Gamma,Re Gamma]]`.
4. One exact rank-six Gram-LLL. Accept exactly rows with `kappa*cap^2<1`,
   adjoin their `i` multiples and compute the Gaussian relation span. There
   are no separate real/imaginary threshold tests.
5. Rescale its annihilator to raw coefficient polynomials, take their
   Gaussian gcd, and use degree-at-most-two field roots and norm-pattern
   membership. Full relation rank excludes nonzero words. Constants-only
   annihilator gives infinity. Other constant-gcd cases are unresolved even
   if infinity is admissible. Save `readout_complete` separately.
6. Transport all completed line covers to original coordinates and verify
   their bases, actions and Grams. Record the smallest-GS fixed-bank bound,
   separately from whether any LLL row passed.

Both polynomial-lattice reductions use the same 20,000-iteration limit.
There is no invariant-core cut, child SVP, zero-lock iteration or chart retry.
A failed attempt is not evidence of candidate emptiness.

## Limits and records

Each case has **30 seconds**, including imports, normalization, both banks,
readout, checkpoints and serialization. Independent checking has **60 seconds**.
The outer **200-second process-group cap** includes all attempts and checking.
Fixture copying/hashing is separate. No arithmetic timing is subtracted.

Exclusive phase checkpoints are written after normalization, the absolute
bank and the relative bank, before subsequent work. A hard timeout preserves
completed checkpoints, stdout/stderr and status. `run/case_i.json` stores each
complete or caught-failure record; `case_records.jsonl` records every attempt;
`results.json` binds them to inputs and checkpoint hashes. Worker exceptions,
timeouts and required-check failures make the aggregate exit nonzero.
Unsupported readout remains an ordinary mathematical decline. Exclusive
`run/` creation prevents repetition.

Phase records, final case records, per-case attempt records and aggregate
JSON are written to unique temporary files, flushed and fsynced, then
published atomically by an exclusive hard link. Incomplete temporary files
are retained. A malformed case record is explicitly recorded as failed and
does not prevent the remaining fixed cases from being attempted. Atomic
`case_attempt_i.json` records remain authoritative if an aggregate timeout
interrupts the optional JSONL log append.

Record all LLL iterations, swaps, reductions and GS recomputations; kernel
and column counts; Gaussian gcd steps, root and membership attempts, line
intersections; written heights and phase/process times. Do not invent native
library arithmetic counts. Compare old outcomes only from saved bound records.

## Independent checks and scope

The checker imports no constructor or optimizer. It verifies normalization
against original `G,J`, reuses pinned corrected absolute-check utilities,
reconstructs Gaussian quadratics/scalings, checks the relative kernel by
ambient complex degree-two contraction with factor `2!/4^2=1/8`, and verifies
realification, LLL, strict tests, Gaussian spans, gcds, field roots, norm
patterns and original-coordinate saturated covers.

Reference controls remain the nine through-cap words in each anisotropic
chart, graph exclusion through five plus a six-energy witness, and the
1,713-point isotropic ball. They are not optimizer inputs. Corrupted
normalization, relative norm and readout certificates must be rejected.
All new verification outputs remain in this directory.

Ordinary LLL is not canonical chart selection. Relative readout does not
guarantee capture. This fixed input-only comparison retains the nontrivial
dense graph and every decline, without claiming unrestricted SVP.
