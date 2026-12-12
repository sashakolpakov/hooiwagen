# Basis normalization and half-degree norm acquisition

**Exact ordinary basis reduction repaired the previous transported-input
failure.** Both presentations of the anisotropic lattice now acquire a
single field-line cover from their input metrics. The dense graph remains
unresolved by either bank. Exact full-bank bounds show that another search
for coefficient combinations inside these banks cannot fix that decline.

The separately frozen run passed in **42.911 seconds**, including independent
checking. All four workers completed; there were no retries or timeouts.
The [old experiment and failures](../dual-gram-relation-acquisition/README.md)
remain unchanged. No old optimizer script was rerun.

## Fixed comparison

The same four `G,J,B` inputs were reused, without supplied relations, slopes,
short vectors or transport inverse. Exact ordinary Gram-LLL precedes a fresh
scalar-orbit chart. On that chart the run tests the absolute quartic bank and
a Gaussian-valued quadratic bank: all three coefficients of
`Norm_(E/Q(i))(z1-Z*z2)`, with proved coefficient divisors and a rank-six Gram.

| Input and cap | Old absolute relations | New absolute relations | Relative Gaussian rank (passing real rows) | Complete cover |
|---|---:|---:|---:|---|
| Native anisotropy, cap 1 | 8 | 8 | 2 (4) | One field line |
| Dense chart of the same lattice, cap 1 | 0 | 8 | 2 (4) | One field line |
| Dense degree-four modulus-four graph, cap 5 | 0 | 0 | 0 (0) | Unresolved |
| Isotropic, cap 4 | 0 | 0 | 0 (0) | Unresolved |

Absolute counts agree for all three references, sharing one reduced basis.
Each successful cover contains all eight nonzero through-cap words. The
native control's previous cover had two lines; its new cover has one.
Successful relative readout has a constants-only annihilator, giving infinity
in the acquired chart and then an original-coordinate line.
**Nonconstant-gcd and degree-two-root branches were reviewed but were not
exercised by this panel.**

Normalization reduced the transported input's largest integer height from
195 to 65 bits. The two reduced ordinary Grams agree; their scalar actions
differ. This is checked normalization on two presentations, not canonical
marked coordinates. The anisotropic pair is an intentional easy control,
with minimum one.

## Retained graph obstruction

The graph's minimum six is independently checked by its complete physical
ball through five and a six-energy witness. Both normalized banks decline.
Their smallest exact Gram--Schmidt squared lengths give:

| Input | Balanced absolute `cap^4 * min GS` | Relative `cap^2 * min GS` |
|---|---:|---:|
| Dense graph | `625/64` | `125/92` |
| Isotropic | `256` | `8` |

Every nonzero integer coefficient vector has squared norm at least `min GS`,
by its last nonzero basis coordinate. All displayed bounds exceed one.
Thus **no integer combination in either fixed unconditioned bank passes the
strict test**. Realification makes the relative statement apply to the whole
Gaussian-integer coefficient lattice. These banks also cannot start zero-lock
conditioning. Other banks, degrees, divisors and references remain open.
An admissible infinity word in a general constant-gcd annihilator is reported
separately from a complete cover.

## Work and verification

| Input | Ordinary normalization seconds | Whole case process seconds |
|---|---:|---:|
| Native anisotropy | 0.033 | 10.449 |
| Dense chart | 0.311 | 8.175 |
| Dense graph | 0.090 | 5.708 |
| Isotropic | 0.004 | 4.298 |

Acquisition processes totaled **28.801 s**. Independent checking took
**13.800 s**, including startup; aggregate execution was **42.911 s**.
Input copying/hashing took **0.047 s** separately. Whole-case times include
imports, failed tests, checkpoints and serialization. There is no overall
SVP speedup claim.

All twelve LLL calls completed. Normalization used 140 iterations, 59 swaps,
103 reductions and 166 GS recomputations. Absolute banks used 247/114/106/224;
relative banks used 67/26/5/35 in the same order. Totals: 454 iterations,
199 swaps, 214 reductions and 425 GS recomputations. Relative acquisition
constructed 12 coefficient polynomials and evaluated 36 relative field norms.
The largest serialized rational height independently observed was 257 bits.
Intermediate LLL heights/times are producer instrumentation, not a measure of
all native operations or temporary values.

The checker imports no optimizer. It verifies normalization and marked
transport; reuses the pinned corrected absolute checker; reconstructs
Gaussian polynomials/divisors and their ambient quadratic-contraction kernel;
and checks realification, LLL, strict tests, spans, gcds and original-coordinate
saturated lines. It checks both nine-point anisotropic balls, 3,729 graph
physical points and the 1,713-point isotropic ball. Corrupted normalization
action, relative kernel and Gaussian readout were all rejected.

See [protocol](PROTOCOL.md), [freeze](../../../../code/research-audits/global-unconditional-audit-2026-12-06/normalized-norm-relation-acquisition/freeze.json), [results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/normalized-norm-relation-acquisition/run/results.json),
[independent verification](../../../../code/research-audits/global-unconditional-audit-2026-12-06/normalized-norm-relation-acquisition/run/independent_results.json),
[read-only post-review](INDEPENDENT_REVIEW.md) and
[aggregate process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/normalized-norm-relation-acquisition/run/process.json). Phase records publish atomically;
all previous records and 27 frozen dependencies are preserved.

## Scope

This implements input-only normalization and relation acquisition with exact
original-coordinate readout and polynomial-bit arithmetic at the fixed tested
degree. The cap enters arithmetic comparisons. Physical-ball enumeration is
confined to independent validation. The
[relative-norm theorem](../RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md)
supplies the half-degree bound; this panel exercises its coefficient
acquisition and constants-only readout on marked lattices.

The dense graph still needs another observation. The result does not establish
uniform chart selection, relation capture, or unrestricted quasipolynomial
quantum SVP. No quantum subroutine, child SVP solver, invariant-core retry or
adaptive zero-lock round was executed.
