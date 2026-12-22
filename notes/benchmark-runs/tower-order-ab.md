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
