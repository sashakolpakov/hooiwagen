# Hooiwagen hall campaign

**69 pending Hooiwagen-only entries across 554 dimension-and-hall slots.** A counted entry requires a reviewed acquisition from the organizer input through basis preparation and final vector search. Each hall uses its own entry cutoff and dimension leader.

| Hall | Occupied dimensions | Vacant dimensions | Replacements ready | Fills ready |
|---|---:|---:|---:|---:|
| SVP | 40 | 237 | 7 | 3 |
| Approx-SVP | 95 | 182 | 20 | 39 |

[Ready entries](STRICT-CAMPAIGN.csv) · [Every dimension and hall](HALL-DIMENSIONS.csv) · [Hall database](entries.sqlite3)

## Archived acquisitions

The earlier tally selected 21 candidates with a documented Hooiwagen stage. For 21 of those selections the producing run used stock in its acquisition chain. A different independently documented acquisition of the same vector can qualify on its own evidence. [Acquisition reviews](acquisition-reviews.tsv) · [Historical candidates and signed receipts](HOOIWAGEN-ENTRIES.csv)

The earlier run inventory documented at least one Hooiwagen stage in 153 of 277 dimensions. It contained no project-method trial for the other 124. That coverage figure includes runs on prepared bases.

## Direct runs on the organizer input

The unchanged phase reader has input receipts for 1,639 fixtures, including those behind 376 public postings. The records report 50,893 actual row calls, 0 completed row calls and 0 signed outputs. Each fixture is counted once even if entrants used it more than once. The reader accepts signed 64-bit coefficients. A conversion failure ends the call before the search.

[Per-posting outcomes](ALL-POSTINGS.csv) · [Reader receipts](benchmark-runs/2026-12-17/literal-hnf-reader/summary.json)

The download audit covers 1,396 seed-zero fixtures in 243 advertised dimensions. It made 1,303 additional calls and checked the input range of 713,477 other rows without invoking the reader on them. Previously exercised rows retain their original measurements. [Download audit](benchmark-runs/2026-12-17/literal-hnf-reader/catalog-summary.json)

The stock-free acquisition archive records 1658 measured trials across 153 dimensions. These are separate from the original raw-reader failures. See the signed outputs, capped searches and preparation receipts in the [stock-free runs](benchmark-runs/2026-12-17/stock-free-hall/README.md).

The separate closed-ball worker also stopped during preparation on rank/index/seed 52/53/0, 60/93/22. [Worker results](benchmark-runs/2026-12-17/literal-hnf-reader/closed-ball-check.json)


## Public comparisons and source credit

The capture contains **376 public postings** in 97 dimensions. The historical displayed-score comparisons require improvement in both length and display. There are **35 additional selected comparisons** using transformations of published vectors. Each carries the original entrant’s credit. [Full credited standings](HOOIWAGEN-ENTRIES.csv) · [Every posting](ALL-POSTINGS.csv) · [All-run comparisons including stock](STANDINGS.md)

The database contains 4 distinct signed vectors with shorter exact length and the same displayed score as the published leader at Approx-SVP rank 178, Approx-SVP rank 250, SVP rank 102. The organizer describes the comparison in terms of vector length. The active queue uses exact lengths and labels a display tie when the acquisition qualifies. [Organizer rules](https://www.latticechallenge.org/ideallattice-challenge/index.php) · [One verified vector per tied-score slot](EXACT-LENGTH-TIES.csv)

The [organizer catalog](organizer-catalog/dimensions.csv) advertises 243 dimensions. The union of its clickable downloads and the posted dimensions contains 277 ranks. 180 catalog ranks have no posting in either hall.
The archived ZIP directories identify [1,396 sample inputs](organizer-catalog/indices.csv) by rank, index and seed.

The archive also holds eligible-length local results at ranks 4, 16, 32, 40, 42. These dimensions have neither an advertised download nor a posting in the snapshot. Organizer acceptance is unconfirmed. They are recorded in the SQLite view `unlisted_local_results` and excluded from the vacancy count.
The official generator returned the archived input bytes for **5 additional hall/dimension candidates** outside the coverage above. Admission at these dimensions has no precedent in the captured standings. [Generator-authenticated candidates](GENERATOR-ONLY.csv)

[Original trial inventory](benchmark-runs/2026-12-17/hooiwagen-readouts/dimension-coverage.csv) · [Organizer rules](https://www.latticechallenge.org/ideallattice-challenge/) · [Separate certified-minima database](certified-minima.sqlite3)

## Capture dates

- SVP, [2026-12-17T20:47:43.539502+00:00](snapshots/6e2000a29e239c3202c6d7fa055500cf2819f81da14d638e5d0e54ae5eb5187d.json.gz)
- Approx-SVP, [2026-12-17T20:47:44.350275+00:00](snapshots/6e2000a29e239c3202c6d7fa055500cf2819f81da14d638e5d0e54ae5eb5187d.json.gz)
