# Exact Gaussian binary optimization from the input

The single frozen run **passed in 1.185296 seconds**, including process startup and independent verification. All 12 valid optimization inputs completed, two invalid inputs were rejected, and the deliberate zero-work stop retained a valid incumbent without claiming optimality. All nine frozen source/panel hashes still match. No earlier benchmark was rerun or changed.

This implements deterministic polynomial-bit exact SVP in **fixed complex rank two**, for arbitrary positive rational Hermitian metrics. It also accepts an arbitrary marked rational Gram `(G,J)` in real dimension four and acquires its Gaussian basis from the input using Euclidean column operations. The optimizer never receives the panel's provenance transports. Unlike the earlier numerical-threshold Gaussian compiler, this constructor uses no loop over energy levels: after reduction, at most 52 exact candidates suffice. It does not solve SVP in growing rank or conductor.

| Frozen case | Exact minimum or outcome | Swaps | Gaussian gcd divisions | Completion candidates | Core seconds |
|---|---:|---:|---:|---:|---:|
| Identity | 1 | 0 | 0 | 16 | 0.002991 |
| Closed boundary and nearest ties | 2 | 0 | 0 | 28 | 0.004446 |
| Coupled rational metric | 11/5 | 0 | 0 | 16 | 0.003556 |
| Graph `h=1+4i,Q=16` | 18 | 0 | 0 | 16 | 0.003175 |
| Graph `h=2+3i,Q=13` | 13 | 0 | 0 | 16 | 0.003099 |
| Unscreened 64-bit graph | 12990860928853181850 | 22 | 0 | 16 | 0.005144 |
| Unscreened 256-bit graph | 257-bit integer | 80 | 0 | 16 | 0.009058 |
| Unscreened 1024-bit graph | 1023-bit integer | 321 | 0 | 16 | 0.034694 |
| Large rational dilation/shear | `11/(5·2^384·(2^127+1))` | 1 | 0 | 16 | 0.006153 |
| Dense marked boundary metric | 2 | 6 | 13 | 28 | 0.008564 |
| Dense 128-bit marked rational metric | 11/5 | 13 | 19 | 16 | 0.010919 |
| Dense marked large rational metric | `11/(5·2^384·(2^127+1))` | 7 | 12 | 16 | 0.018089 |
| Indefinite metric | rejected | — | — | — | 0.000075 |
| Invalid marking | rejected | — | — | — | 0.000146 |
| Zero-work control | incomplete; incumbent 11/5 | — | — | — | 0.000576 |

The exact large integer minima are retained in [results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-binary-reduction/results.json). The high metric uses a 192-bit diagonal dilation, a 512-bit Gaussian shear, and a 127-bit scalar denominator. No large input was screened for convenient behavior. The dense marked cases use ordinary unimodular four-dimensional basis changes, so the supplied coordinates do not expose a Gaussian basis.

The run performed 450 swaps and 216 completion-candidate evaluations. There were 44 Gaussian gcd divisions in marked-basis acquisition. The total of 1200 charged structural operations includes the one attempted charge that triggers the zero-work stop. These are not counts of all integer arithmetic instructions. Explicit checkpoints observed numerator heights up to 2048 bits and denominator heights up to 522 bits. The compact per-case JSON payloads total 2,218,196 bytes before their byte-count fields; the pretty-printed combined result file is 2,486,460 bytes. Full transcripts, rather than an unpriced recovery oracle, are preserved.

Core timers sum to 0.110684 seconds and include validation, chart recovery, reduction, completion, and atomic incumbent checkpoint writes. They stop before final rational-string encoding and result serialization. The independent check took 0.822400 seconds internally and 0.938215 seconds including its subprocess startup. Worker wall time was 1.110691 seconds; the enclosing 1.185296 seconds also includes source-hash verification, interpreter/process startup, and waiting overhead. These nested times must not be added. The imposed aggregate cap was 30 seconds. There was no timeout.

The [independent checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-binary-reduction/check_independent.py) imports no optimizer. It validates original Grams/actions, every Gaussian module operation and Euclidean chain, exact denominator accounting, the final integral unimodular basis, every reduction step, and each Schur certificate. It reconstructs all closed completion candidates, including the four norm-four second coordinates and every nearest tie, and checks the original-coordinate witness. Five independent exhaustive coordinate boxes, bounded using the exact inverse Gram, cover 1341 points in total and agree with the reported minima. Four corruptions—transform, closed-boundary coverage, nearest-tie coverage, and witness—are rejected. The zero-work checkpoint is independently verified as a nonzero original-coordinate incumbent; its `minimum` field is an upper bound because its status is `incomplete`.

For later composition, the record with id `graph_1_plus_4i_q16` contains minimum 18 and original graph-basis coordinates `(1,-4,-1,0)`: `x=1-4i`, `k=-1`, and `y=(1+4i)x+16k=1`. Its reduced Hermitian parameters are `(a,b,c)=(18,18,-2+8i)`, with Schur complement `128/9 >= 18/4`. All 16 required completion candidates have energy at least 18. This is a machine-readable factor certificate; composing it with another lattice requires a separately established tensor theorem and a certified base minimum. No base-lattice search is included here.

The [protocol](PROTOCOL.md), [proof](THEOREM.md), [frozen hashes](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-binary-reduction/freeze.json), [process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-binary-reduction/process.json), [summary](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-binary-reduction/summary.json), and [independent results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-binary-reduction/independent_results.json) preserve scope and accounting. The mathematical design was independently reviewed in [the Gaussian tensor and correlation audit](../GAUSSIAN_TENSOR_AND_CORRELATION_AUDIT.md). The result supplies an exact practical primitive on arbitrary written metrics in fixed dimension; the original unrestricted global target remains unresolved.
