# Complete basis-direction product bank

The frozen run repaired the previous chart miss and certified the regression
minimum **6**. All 248 basis columns were processed, yielding 48 distinct
orthogonal flags. Four cases returned EXACT and four remained UNKNOWN.
Independent replay and [postreview](INDEPENDENT_REVIEW.md) passed.

See [protocol](PROTOCOL.md), [seal](../../../../code/research-audits/global-unconditional-audit-2026-12-06/basis-direction-product-bank/freeze.json), [results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/basis-direction-product-bank/run/results.json)
and [independent checks](../../../../code/research-audits/global-unconditional-audit-2026-12-06/basis-direction-product-bank/run/independent_results.json). The
[earlier bank and its failures](../arithmetic-rounded-products/README.md)
remain unchanged. No old optimizer/checker main was rerun.

Each basis column supplies its E-line and metric orthogonal complement.
The checker reconstructs the metric covector from the original orbit Gram,
independently of the producer's field formula. These physical flags are
chart-independent for a fixed basis; the basis itself is not canonical.
All unique flags are evaluated before the declared first-cover readout.

| Input | n | Columns | Flags | Outcome | Energy | Worker seconds |
|---|---:|---:|---:|---|---:|---:|
| Graph regression Q4 | 4 | 8 | 5 | EXACT | 6 | 0.134 |
| Coupled free metric | 8 | 16 | 2 | EXACT | 2 | 0.160 |
| Fresh dense graph Q4 | 8 | 16 | 6 | UNKNOWN | 6 | 0.602 |
| Fresh coupled graph Q8 | 16 | 32 | 27 | UNKNOWN | 48 | 16.151 |
| P17 direct sum R | 8 | 16 | 5 | EXACT | 2 | 0.394 |
| P97 direct sum R, weights 1,4 | 16 | 32 | 1 | EXACT | 3 | 0.742 |
| U193 direct sum R, weights 1,8 | 32 | 64 | 1 | UNKNOWN | 3 | 4.862 |
| U193 direct sum U193 | 32 | 64 | 1 | UNKNOWN | 3 | 4.824 |

UNKNOWN energies are attaining incumbents, not certified minima. The two
dense graphs declined. The unequal nonfree child stopped at 25,001 attempted
entries, at most 25,000 processed nodes. The balanced nonfree bank declined
with best pair score exactly 1. No archived U193 witness or minimum was used.

The regression succeeds at zero-based basis column 6, of energy 8. Its sharp
score is 1/2 at rounded cap 4; both saturated children have lower bound 8,
and an input-derived basis vector attains 6. The other energy-8 column fails
with score 49/8, while the shorter-column flags have score 49/16. Every
column was tested; the successful direction was not supplied or singled out.
Its Fock scores are 2, 16/9 and 1024/1225 at powers 1, 2 and 4: only the
last passes, while inherited powers fail. The sharper SOS gate actually
certifies the cover.

There were 144 main tests: 9 single-ray passes, 8 pair passes and 127 failures.
All 144 Fock diagnostics were recorded, with 7, 7 and 8 passes at powers
1, 2 and 4. Five selected covers produced six children: four determinant/grid
exclusions, the P97 optimum verified in 177 nodes, and the stopped nonfree
search. All three earlier exact minima were preserved.

## Cost and scope

The new wrapper measured **60.541121 seconds**, including 29.725010 seconds
for main worker processes and 27.253550 seconds for the checker process.
Worker-internal times total 27.867995 seconds; checker-internal time was
27.118662 seconds. Other time includes serialization and process management.
New input-copy/sealing took 0.089502 seconds. Top-level interpreter startup
is not separately timed; child startup and all failed hypotheses are included.

Inherited preparation is charged separately. Its stored metric-preparation
component is **0.435211 seconds**. Since earlier chart acquisition was not
separately timed, the conservative inherited envelope is the entire old
worker-process cost, **18.914416 seconds**, plus old fixture/sealing time,
**0.292569 seconds**. The 0.435211-second component is INSIDE that envelope;
do not add it again. New run/sealing plus this envelope total 79.837608
recorded seconds. No prior computation was declared free or rerun.

The run acquired 96 image ideals and charged 608,086 instrumented operations,
including 21,585 Gaussian Euclidean divisions, 11,958 column combinations,
96 relative field norms and 248 basis directions. The largest observed
rational numerator/denominator height was 743 bits. Native FLINT/GP work is
priced by time rather than included in every Python counter. No process or
Gaussian-division cap was hit; the nonfree child's node stop is retained.

The checker imports no producer. Pinned independent helpers check image
lattices, Smith primitivity and both unary trees; new independent code checks
all original flag identities, deduplication, complete schedule and first-cover
selection. Three corruptions were rejected. All 37 sealed hashes were
unchanged. The separate canonical-unitary/spectral backend was not used.

This is a practical extension for marked rank-two inputs, not unrestricted
QP SVP. Useful-direction capture for arbitrary bases and complete priced
unary optimization remain unresolved. Complete declines concern this finite
bank, not all possible banks.

Results SHA256: `3242c6cb2bd85f2f86cbb3f0b8e50f0fcdf6fe84156294c5bb40988a500d74a9`.
Independent SHA256: `d78525a96976e4dfdff969c2be0c234d30956f35b6e5894a95e6eed28c8afa52`.
