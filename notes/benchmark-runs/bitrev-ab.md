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

## Dyadic 512-1024-1 A/B from shared width-42 terminal (23 Dec 2026)

Width 54, tours 3, nodes 1e6, `--basis` = cold width-42 terminal.
Cutoff (Approx) 274,583,112,094.

| Arm | Wall | Events | best_native q |
|---|---:|---:|---:|
| ascending | 1250.4 s | 35 | 191,436,309,046,085 |
| bitrev | 1478.0 s | 47 | **61,357,822,946,075 (−68.0%)** |

Bitrev wins decisively on the dyadic input too (3.1× in q). No
qualifier yet (still 223× above cutoff); bitrev continuation
(width 66) launched from the bitrev terminal.

## 444 bitrev continuation

vac3-444 (bitrev, width 78, from bitrev width-66 terminal):
`best_native 1,000,465,433,135` (8 events, completed), improving on
1,244,979,945,463. Next: width 90 bitrev from its terminal.

Caveat: single-input A/B at one schedule; wall times under shared-host
load vary. Adopted as a try-both arm (run both orders from a terminal
frame when time permits), not as a default replacement.

## Fiber-aligned BKZ row ordering (24 Dec 2026)

`progressive_bkz.py --fiber-e E` orders basis rows by dominant tower
fiber (squared mass on coordinates ≡ u mod E). Coordinate permutation
alone is a Gram-invariant no-op for BKZ (measured: byte-identical
outputs at 442 and 150 under capped BKZ-30/40) — row order is the
only ordering BKZ sees.

Rank-150 frame (svp150 width-54 terminal, init shortest row
56,045,362), BKZ-40 capped 1200 s:

| Arm | Shortest row after |
|---|---:|
| natural order | 38,322,244 |
| fiber e=2 (deg-75 subfield) | 38,523,358 (+0.5%, worse) |
| fiber e=13 (not a subfield step: 13∤150) | 36,450,175 (−4.9%) |

Inconclusive: capped partial tours dominate the signal; e=13 gain
cannot be a tower effect (13 does not divide 150) and is within
ordering noise. Not adopted. Retest only with completed tours and
valid e | n (e.g. e=15, deg-10 subfield of 151) if pursued.

Valid-step fiber row-order tests (24 Dec 2026, rank-150 frame, BKZ-40 capped 1200 s):
nat 38,322,244; e=2 (deg-75) 38,523,358; e=5 (deg-30) 43,854,452;
e=15 (deg-10) 36,847,465. Gains/losses within ordering noise at capped
tours; e=15 −3.9% ≈ invalid-step e=13 −4.9%. Not adopted.

BKZ-50 flush failures (24 Dec 2026): progressive BK50 stages at ranks
150 (2400 s cap), 162 (2400 s cap) and 442 BK40-at-3600 s all failed
with 0-byte output (single block enumeration subproblem exceeds cap
granularity; fplll checks time only between tours). BK40 flushes at
caps >=1200 s. Treat BK50 as unavailable on this host class without
strategy-file pruning (fpylll DEFAULT_STRATEGY via BKZ.reduction
without MAX_TIME, single call, external timeout risk accepted).
