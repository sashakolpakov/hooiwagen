# Tower-order A/B benchmarks

## Definitions

- **Baseline**: run `benchmark.py` with the natural power-basis coordinate order (`j = u + k*d` in the tower grid, i.e. the identity order on columns 1..n-1 of the HNF).
- **Tower**: run `benchmark.py` with `--tower-order`, which applies a deterministic tail-column grid permutation before reduction/search and unpermutes before `Basis.verify`. The permutation keeps column 0 (the HNF modulus column) fixed.
- **Block-widths**: baseline order but search widths chosen as multiples of a grid factor (secondary variant).

All runs use the same verifier (`Basis.verify` on the original HNF), same params unless noted: `--hall approx --gmp-rows --wide-search --widths 30 42 --tours 1 --nodes 200000 --seconds 300`.

## Fair A/B results (verified qualifier q)

| Input | m (factors) | Baseline q | Tower q | Block-widths q | Winner |
|---|---:|---:|---:|---:|---|
| 220-253-0 | 11*23 | 6,327,952,247 | 5,368,594,844 | 6,752,819,544 | tower (-15.2%) |
| 220-484-0 | 4*121 | 5,784,846,540 | 6,374,949,167 | — | baseline |
| 220-726-0 | 2*3*121 | 7,093,634,689 | 3,666,976,012 | 7,771,239,015 | tower (-48.3%) |
| 222-223-0 | 223 | 5,105,521,440 | 5,919,710,669 | 4,836,378,738 | block-widths (-5.2%) |
| 222-446-0 | 2*223 | 5,374,704,338 | 6,351,789,720 | — | baseline |
| 224-339-0 | 3*113 | 7,016,006,100 | 7,016,006,100 | — | tie |

## End-to-end try-both (validated)

Try both baseline and tower, keep smaller `Basis.verify`-verified q:

- 220-253-0: baseline 6,327,952,247 / tower 5,368,594,844 → picked tower
- 220-484-0: baseline 5,784,846,540 / tower 6,374,949,167 → picked base
- 220-726-0: baseline 7,093,634,689 / tower 3,666,976,012 → picked tower
- 222-223-0: baseline 5,105,521,440 / tower 5,919,710,669 → picked base
- 224-339-0: baseline 7,016,006,100 / tower 7,016,006,100 → picked base (tie)

## Interpretation

The natural power-basis order is already the tower row order (`j = u + k*d`). A column-first transpose breaks adjacency. The effect is instance-dependent but can be large (-48% on 220-726-0). The retained rule is: try baseline and alternate order, keep the smaller verified q; block-aligned widths are a secondary variant.

## Semantics fixed (23 Dec 2026): preparation-only permutation

The code as committed at `1d12bc4e1`/`e94910ead` set the column permutation before `prepare()`, so preparation rows were permuted but `lift()` checked HNF membership in original coordinates — `--tower-order` crashed in `lift` (reproduced locally and on the remote runner, rank 52 and rank 4). The recorded A/B numbers above come from an earlier deployed state. Fixed semantics, now implemented and tested:

- The permutation applies **only to preparation** (reduction order). `prepare()` unpermutes worker rows before `lift()` and returns a natural-coordinate frame; the permutation is cleared before search, so trace words verify directly (`Basis.verify` in `native_events`).
- `--tower-order` step = smallest factor of `support−1` (unchanged). `--tower-step D` (S10) uses explicit step `D` on the ragged tail grid.
- Reproduction check: fixed `--tower-order` on 220-726-0 (same schedule) gives `q=3,666,976,012` — bit-identical to the recorded tower value above. Baseline path unchanged (rank-52 and rank-4 smoke tests verified).

So `--tower-order` is retained, honestly named: a preparation-order variant, try-both with baseline.

## S11 packet-aligned widths (23 Dec 2026, same schedule as Fair A/B)

| Input | Widths | q | vs baseline | vs tower (auto) |
|---|---|---:|---:|---:|
| 220-726-0 | 33 44 (d=11) | 5,713,045,399 | −19.5% | worse than 3,666,976,012 |
| 220-253-0 | 30 40 (d=10) | 6,327,952,247 | = baseline | worse than 5,368,594,844 |

## S10 conductor-step preparation order (23 Dec 2026, same schedule)

| Input | Step | Relative degree from | q | vs baseline | vs tower (auto) |
|---|---|---|---:|---:|---:|
| 220-726-0 | 11 | subfield conductor 66/33 | 5,291,603,458 | −25.4% | worse |
| 220-726-0 | 2 | subfield conductor 242/121 | 4,651,530,939 | −34.4% | worse |
| 220-253-0 | 10 | subfield conductor 23 | 5,735,730,543 | −9.4% | worse than 5,368,594,844 |

Conductor steps beat baseline on both inputs but lose to the arbitrary smallest-factor tail grid on both. No conductor-specific advantage demonstrated; keep `--tower-step` as an available arm, default stays auto step via `--tower-order`.

Additional point (23 Dec 2026): 224-339-0 `--tower-step 2` (subfield conductor 113, relative degree 2) gives `q=6,540,425,748` vs baseline/tower-auto `7,016,006,100` (−6.8%; auto grid tied baseline on this input). Tally for conductor-step: beats baseline on 4/4 tested inputs (726 step2 −34.4%, step11 −25.4%; 253 step10 −9.4%; 339 step2 −6.8%), beats auto grid on 1 of 3. Retained as a standard try-both arm alongside auto `--tower-order`; neither is default over the other.

## Vacancy relaunches (S14, 23 Dec 2026)

From width-30 terminal bases, `--basis`, seconds 3600, widths 30/42/54, tours 3, nodes 10^6:

| Input | Outcome | Best verified q (best_phase) | Approx cutoff | Ratio |
|---|---|---:|---:|---:|
| 442-443-0 | completed finite schedule, no qualifier | 7,112,801,740,969 | 204,790,902,469 | 34.7× above |
| 448-449-0 | completed finite schedule, no qualifier | 8,477,010,288,347 | 210,287,901,037 | 40.3× above |

Completed schedules improved the first wall-limited attempts by ~90× but remain far above cutoff. Next vacancy lever is frame quality, not schedule length (S13 BKZ on terminal frame; longer/larger-width schedules from the width-54 terminal basis).
