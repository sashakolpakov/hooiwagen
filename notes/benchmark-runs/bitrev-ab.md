# Bit-reversed window order A/B (23 Dec 2026)

`--window-order bitrev`: tour windows visited in van der Corput
(bit-reversed) order — the dyadic packet order from the block-profile
proof, adapted as a search-order variant. Implementation:
`observed_tours_wide_rows.cpp window_starts(..., bitrev)` + runner flag.

## Smoke (rank 52, wide-search, seconds 25, nodes 2000, tours 1, width 30)

| Arm | q |
|---|---:|
| ascending | 4,568,025 |
| bitrev | 4,427,767 (−3.1%) |

## 444-669-0 from shared width-54 terminal (BKZ-20 frame)

Same frame (`/tmp/vac2-444-669-0/width-54/terminal.basis`), width 66,
tours 3, nodes 1e6. Ascending arm = vac2 width-66 stage; bitrev arm =
`/tmp/bitrev-444`.

| Arm | Stage wall (approx) | Events | best_phase q |
|---|---:|---:|---:|
| ascending | ~1157 s (2039.9 total − 882.6 width-54) | 14 | 1,356,602,400,998 |
| bitrev | 1171.7 s total run | 18 | **1,244,979,945,463 (−8.2%)** |

Both `completed finite schedule`, no qualifier (cutoff 206,432,426,716).
Bitrev wins this A/B beyond the 5% adoption threshold in TECHPLAN S12.

## Pending

- Dyadic 512-1024-1 A/B from shared width-42 terminal (arms launched 23 Dec).
- 444 continuation on bitrev arm (width 78) launched 23 Dec.

Caveat: single-input A/B at one schedule; wall times under shared-host
load vary. Adopted as a try-both arm (run both orders from a terminal
frame when time permits), not as a default replacement.
