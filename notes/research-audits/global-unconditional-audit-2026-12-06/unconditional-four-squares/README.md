# Unconditional integer four-squares backend and fixed-degree GP integration

The first frozen run passed its complete 30-second panel in **25.231 seconds**,
including Python startup, GP startup and all nine leaf-worker startups.
The independent verifier checked **232 integer sum-of-four-squares identities**
and both added field identities exactly. No target, seed, source or result was
changed after freezing, and no timed run was repeated.

This removes the exhaustive integer-leaf primitive from an isolated copy of
the existing four-square tower replay. It does **not** implement the complete
saturated embedding, conductor-doubling reduction, Lenstra–Silverberg
normalization, or global SVP algorithm. The integrated GP replay is explicitly
limited to the real degrees **1, 2 and 4 inside Q(zeta_16)**.

## Algorithm and review

[four_squares.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/four_squares.py) implements the amended unconditional trial
in [Pollack–Treviño, Section 4](https://www.pollack-math.net/finding4squares.pdf).
It accepts verified square roots of minus one even for composite residuals;
there is no large-integer primality or factorization call. Gaussian gcds and
a **right** Hurwitz gcd produce the answer, and an exact norm-one unit makes
half-integral quaternion coordinates integral. Every returned identity is
checked exactly. The only four-square table covers 0 through 20. Two-square
searches concern sieved primes bounded by the input bit length; no exhaustive
four-square fallback remains.

The small-prime cutoff is the input bit length rather than the paper's
optimized cutoff. [INDEPENDENT_PROOF_REVIEW.md](INDEPENDENT_PROOF_REVIEW.md)
checks arithmetic orientation, nearest-grid contraction, primitivity,
integralization, and unconditional expected polynomial **bit** cost for this
adaptation. We do not transfer the paper's sharper operation bound verbatim.

The library accepts an injected random source and defaults to `SystemRandom`.
The frozen seed is a reproducible test choice, not an expected-time guarantee
for that deterministic execution. Python's decimal-string digit restriction
is disabled in the adapter workers and JSON verifier, so that interface does
not impose the default 4,300-digit input ceiling.

## Frozen panel and outcomes

[PROTOCOL.md](PROTOCOL.md), [panel.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/panel.json) and [freeze.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/freeze.json)
were written before executing the backend. [run_once.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/run_once.py) enforces
one 30-second process-group cap and would kill all GP and Python descendants
on timeout. [process.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/process.json) records the successful first run.

The integer panel contains every value 0 through 200 and 22 fixed higher
inputs: powers of two, exact squares, composites and specified sums at
64, 128, 256, 512 and 1024 bits, plus two powers of three. All 223 passed.
The slowest six calls were:

| Frozen input label | Input bits | Random trials | Seconds |
|---|---:|---:|---:|
| `power_three_646` | 1024 | 806 | 6.745 |
| `composite_1024` | 1024 | 772 | 5.708 |
| `fixed_sum_1024` | 1024 | 412 | 3.218 |
| `square_1024` | 1024 | 323 | 2.823 |
| `square_512` | 512 | 1279 | 1.559 |
| `fixed_sum_512` | 512 | 1335 | 1.405 |

All per-call times, rejection counts and coordinates remain in
[frozen_run/integers.jsonl](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/frozen_run/integers.jsonl). The two square inputs
above went through the same general backend; the panel did not supply their
representations or select a separate square shortcut.

The adapter preserves the original tower and normalization code from
[experiments/dyadic_four_squares.gp](../../../../code/experiments/dyadic_four_squares.gp).
It replaces only `four_integer`, then adds the two frozen targets. The original
quartic `4 + T1` passed, as did its supplied large-denominator quaternion
rotation: the observed denominator had 1,330 bits and one normalization
reflection reduced its field-norm bit length from 5,319 to 379.

The added rational `(2^128+51)/(2^64+13)` passed with a 193-bit integer leaf.
The genuinely nonrational full-quartic target **`2^160 + T1`**, with no supplied
representation, used four integer leaves of **640, 321, 522 and 363 bits**.
It required 21 exact normalization reflections and returned coordinates with
at most 354 numerator bits and 276 denominator bits. Its largest leaf took
1.735 seconds and 868 random trials. Every leaf output is retained in
[frozen_run/leaves/](frozen_run/leaves/), and the exact field coefficients and
normalization checks are in [frozen_run/gp.stdout](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/frozen_run/gp.stdout).

[verify.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/verify.py) imports no construction routine. It checks each integer
identity and independently multiplies the rational field coefficients in
`Q[X]/(X^8+1)` for both added targets. It also checks that those target
coefficients are exactly the preregistered ones. Verification took 0.009
seconds outside the main cap; [verification.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/verification.json) records
its results. These are exact certificates of the constructed outputs, not
experimental proofs of an asymptotic running-time bound.

## Work and timing

| Phase | Seconds |
|---|---:|
| Worker setup and backend import | 0.005 |
| 223 integer calls, including preprocessing and record writes | 21.805 |
| GP process, including all nine leaf startups and normalization | 3.368 |
| Complete capped process group | **25.231** |
| Independent verification, outside cap | 0.009 |

The integer routines themselves account for 21.792 seconds in the main
integer panel and 2.409 seconds inside the GP leaves. Those are nested timing
components, so they must not be added to the process total a second time.

Across all 232 calls there were 10,797 random trials: 8,095 mod-four
rejections, 391 coprimality rejections, 2,160 modular-square-root rejections,
33 residual-one acceptances and 118 verified-root acceptances. The other 81
calls reached the constant table after preprocessing or immediately.

The saved counters include 3,281 Gaussian gcd steps, 4,323 Hurwitz gcd steps,
1,755 half-grid quotient choices, 55 half-integral gcd normalizations,
81 integralizing-unit attempts, 3,629 preprocessing trial divisions,
97,589 smooth-factor trial divisions and 15,102 sieve marks. The maximum
observed modulus was 1,748 bits and the largest recorded intermediate integer
was 6,996 bits. These count specified operations, not every machine
instruction; the bit counter excludes hidden temporaries in native modular
exponentiation. Full per-stage and aggregate counters are retained in
[verification.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/verification.json).

The original GP source is unchanged; its frozen SHA-256 is
`eae990ac1480867304ca712e9495cf5c801ad79ad3b831fd99774e096c5da4a1`.
The adapter's successful high-height test closes one concrete arithmetic
implementation gap in the global metric-transport route. Acquisition and
optimization of arbitrary lattice inputs remain separate requirements.
