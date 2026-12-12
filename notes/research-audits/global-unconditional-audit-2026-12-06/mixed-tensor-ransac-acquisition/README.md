# Mixed tensor acquisition with exact-consensus RANSAC

The single frozen run **passed independent verification in 23.735 seconds**.
The two anisotropic inputs yield certified line covers. The dense graph and
isotropic controls still decline, with exact full-bank lower bounds explaining
the failures. This does not close the global acquisition problem.

A later, separately recorded [pointwise/energy-grid composition](../ENERGY_ROUNDED_MIXED_PAIR_GRAPH_REPAIR.md)
does certify the dense graph's minimum six. The frozen bank failure below
remains unchanged; the later certificate uses a different metric-derived
polynomial and exact energy rounding.

The [fixed protocol](PROTOCOL.md) preserves the four previous inputs and all
earlier failed banks. The input includes no relation space or short vector.

This experiment implements three existing mathematical operations together:

- [Mixed holomorphic contraction](../HOLOMORPHIC_MIXED_PRODUCT_CAPTURE.md)
  reacquires norms for six products of the relative coefficient quadratics.
- [Full integer-valued acquisition](../INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md)
  uses the complete degree-four simplex, then
  [zero-lock quotient reduction](../ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md).
- [Exact-consensus RANSAC](../RANSAC_POLYNOMIAL_RIGIDITY.md) fits three random
  combinations of the product-family equations and verifies every original
  equation on the entire fitted complex locus before acquiring a line cover.

Eight seeded sparse products are tested per input before the full bank. All
norm and consensus decisions are exact. At six columns a numerical sketch
would not provide a useful implementation comparison; the broader sparse
tensor/sketch route is discussed separately in
[the continuation note](../SPARSE_TENSOR_RANSAC_CONTINUATION.md).

The new bank can discover a union certificate even if its individual factors
were not accepted. Neither the full integer-valued lattice nor complete
fitting within the product family guarantees a useful relation on every
input. For example, a relation proportional to
`A0*A2-A1^2/4=-i*(ad-bc)^2` need not belong to the two-factor family used here.
An empty hypothesis family is not an empty lattice ball.

Cold preprocessing reuses certified input-only arithmetic from
[the normalized experiment](../normalized-norm-relation-acquisition/README.md).
Its entire earlier per-case process is charged conservatively. Incremental
acquisition, independent checking and process startup are reported separately.
No earlier optimizer or benchmark main is rerun.

## Results

| Input | Cap | Sparse products accepted | Final Gaussian zero rank | Result | New case process |
|---|---:|---:|---:|---|---:|
| Native anisotropy | 1 | 3/8 | 5 | One infinity line | 3.350 s |
| Dense integral transport | 1 | 3/8 | 5 | One infinity line | 2.913 s |
| Archived dense quartic graph | 5 | 0/8 | 0 | Decline | 2.411 s |
| Isotropic control | 4 | 0/8 | 0 | Decline | 2.242 s |

The two covers contain all eight nonzero through-cap words of their respective
inputs. Independent physical references also retain the graph's minimum six
(only the origin through cap five), and all 1,713 isotropic through-cap words.
There were no worker failures or timeouts. All 32 sparse attempts, including
26 rejected tests and repeated draws, are saved.

Every full integer-value row lattice has index one. Thus this panel does not
exercise a new fractional integer-valued division. After the sparse tests,
quotient reduction adds four and six real zero directions respectively to the
successful inputs, reaching rank ten. Conditional norms are sometimes strictly
smaller than original norms, but **every accepted lift also passes its original
unconditioned norm test**. This run does not demonstrate a threshold crossing
that requires zero-lock conditioning.

For the two declines, the independently verified smallest Gram--Schmidt pivot
times `cap^4` is respectively **625/512** and **32**. For any nonzero integer
combination, its last nonzero reduced coordinate contributes at least the
smallest pivot to squared norm. Hence no integer combination in either full
declared bank satisfies the strict certificate test. These are bank-specific
obstructions; they do not rule out other degrees, spaces or reference metrics.
The successful cases terminate with quotient floor exactly one.

## RANSAC branches actually exercised

Each input's first compressed system passed full consensus. All four finite
product families were empty, certified by four compression Groebner calls and
14 Rabinowitsch consensus calls. There were no rejected compression trials.
The two successful covers came from the separately checked infinity-squared
chart. The two declines also performed six Gaussian gcd steps each in the
infinity-mixed chart and found no member.

**Nonempty finite sampling, the six-slice branch, joint-field acquisition and
algebraic slope factorization were not exercised.** Their source was reviewed;
this run makes no execution claim for those branches. Fixed seeds and four
successful consensus checks do not establish empirical or worst-case success
probabilities. The [rigidity theorem](../RANSAC_POLYNOMIAL_RIGIDITY.md) applies
to uniformly sampled compression of an already written family, independently
of the unresolved probability of acquiring a useful bank.

## Accounting and independent checks

The acquisition process took 11.037 seconds. The independent checking process
took 12.481 seconds (11.401 seconds inside its checker). Total outer-process
time was 23.735 seconds; fixture copying and hashing took 0.0365 seconds.
The conservatively charged inherited case processes total 28.631 seconds,
giving 39.668 seconds for inherited preprocessing plus new acquisition, or
52.367 seconds including this run's checking and outer-process costs. These
are composed accounting figures, not a new cold replay.

There were 144 local permanent/norm contractions, 1,980 simplex points,
5,940 quadratic evaluations and 11,880 product evaluations. Four HNFs used
990-by-12 value matrices. Nine quotient LLL calls recorded 192 iterations,
75 swaps, 49 size reductions and 133 GS recomputations. Twenty primitive
rank increases were checked. Maximum serialized rational height was 317 bits.
Native library arithmetic operations are not inferred from wall time.

The independent checker reconstructs physical quadratic contractions, proves
the complete value lattice using Smith index and inclusion, verifies every
primitive conditional lift and height bound, replays whole-locus consensus,
checks original-coordinate saturated covers and complete small physical
references, and rejects three corrupted artifacts (kernel, value lattice,
conditional norm). It imports no new producer. All 29 frozen hashes are bound.

Authoritative artifacts: [freeze](../../../../code/research-audits/global-unconditional-audit-2026-12-06/mixed-tensor-ransac-acquisition/freeze.json), [results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/mixed-tensor-ransac-acquisition/run/results.json),
[independent checks](../../../../code/research-audits/global-unconditional-audit-2026-12-06/mixed-tensor-ransac-acquisition/run/independent_results.json), [summary](../../../../code/research-audits/global-unconditional-audit-2026-12-06/mixed-tensor-ransac-acquisition/run/summary.json),
[outer process](../../../../code/research-audits/global-unconditional-audit-2026-12-06/mixed-tensor-ransac-acquisition/run/process.json), [preprocessing provenance](../../../../code/research-audits/global-unconditional-audit-2026-12-06/mixed-tensor-ransac-acquisition/provenance.json),
and [read-only independent postreview](INDEPENDENT_REVIEW.md).
The result SHA256 is
`7e267b8e5478f70eee35df9879135303c01bf79c38d60786c21542afde924218`;
the freeze SHA256 is
`ef7a9ef72199e92047cb0a21fab5704a6c498e95ca0547ed05e2f5f4539e290a`.
