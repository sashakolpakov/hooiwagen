# Whole-list assessment

The database covers **375 public postings** in 97 dimensions. The [Hooiwagen entry list](HOOIWAGEN-ENTRIES.csv) covers **56 distinct slots**. A strict win requires a lower squared length and a lower displayed score.

[Local standings, highest rank first](LOCAL-STANDINGS.csv) · [Every public posting](ALL-POSTINGS.csv) · [Every dimension and hall](HALL-DIMENSIONS.csv) · [SQLite database](entries.sqlite3) · [All-run project archive](Darmstadt-Review.zip)

| Hall | Postings | Occupied dimensions | Leaders beaten using project inputs | Leaders beaten using credited public inputs | Vacancies | Vacancies filled by Hooiwagen |
|---|---:|---:|---:|---:|---:|---:|
| Approx-SVP | 275 | 95 | 4 | 33 | 182 | 10 |
| SVP | 100 | 40 | 5 | 2 | 237 | 2 |

The local standings improve **44** published leaders and fill **12** vacancies. Each row identifies the official entrant and the credit for the local result. [Public-vector source credits and review files](Darmstadt-Credited-Review.zip) · [Alternate inputs for existing slots](ALTERNATE-INPUTS.csv)

Project entrants already lead **3** slots on the official halls. The pending list improves **1** of those existing leads. Together, posted leads and pending results cover **58 of 554 slots**. The dimension sheet identifies each published project lead.

The database contains 4 distinct signed vectors with shorter exact length and the same displayed score as the published leader at Approx-SVP rank 178, Approx-SVP rank 250, SVP rank 102. The organizer describes the comparison in terms of vector length. Acceptance with an unchanged display is unconfirmed. [Organizer rules](https://www.latticechallenge.org/ideallattice-challenge/index.php) · [One verified vector per tied-score slot](EXACT-LENGTH-TIES.csv)

The [organizer catalog](organizer-catalog/dimensions.csv) advertises 243 dimensions. The union of its clickable downloads and the posted dimensions contains 277 ranks. 180 catalog ranks have no posting in either hall.
The archived ZIP directories identify [1,396 sample inputs](organizer-catalog/indices.csv) by rank, index and seed.

The archive also holds eligible-length local results at ranks 4, 16, 32, 40, 42. These dimensions have neither an advertised download nor a posting in the snapshot. Organizer acceptance is unconfirmed. They are recorded in the SQLite view `unlisted_local_results` and excluded from the vacancy count.
The official generator returned the archived input bytes for **5 additional hall/dimension candidates** outside the coverage above. Admission at these dimensions has no precedent in the captured standings. [Generator-authenticated candidates](GENERATOR-ONLY.csv)

## All-run project comparisons with individual public entries

| Hall | Posted entries beaten with a project vector in the same dimension | Of all postings, beaten on the identical index and seed |
|---|---:|---:|
| Approx-SVP | 33 | 9 |
| SVP | 11 | 2 |

Both columns require that the project vector qualifies for the same hall as the posting. A dimension result can use another index or seed. Multiple postings may share a dimension. Each posting has one CSV row with its signed vector path, entrant, date, score and comparison results.

Project entries have documented runs. Some use previously prepared inputs. The credited public-vector group includes rotations and transfers between conductors. A transfer can beat a target hall score while being longer than the published donor. The database preserves the source and attribution.

The organizer tests the SVP length cutoff first and the Approx cutoff second. A shortest-vector proof settles that particular lattice. Another seed can still improve the dimension. [Organizer rules](https://www.latticechallenge.org/ideallattice-challenge/)

## All-run project archive, including stock-only outputs

| Hall | Rank | Index / seed | Public display | Project display | Squared length | Action |
|---|---:|---|---:|---:|---:|---|
| Approx-SVP | 52 | 53 / 2 | 1975 | 1,965 | [3,861,379](vectors/53-2/3861379-5a3265f8a378104f.txt) | improve leader |
| Approx-SVP | 54 | 81 / 14 | Vacant | 1,989 | [3,955,005](vectors/81-14/3955005-dd81d946d7edd69d.txt) | fill vacancy |
| Approx-SVP | 56 | 87 / 8 | Vacant | 2,032 | [4,128,075](vectors/87-8/4128075-471748bb8434685a.txt) | fill vacancy |
| Approx-SVP | 58 | 118 / 1 | 2082 | 2,054 | [4,218,775](vectors/118-1/4218775-0f9764f917dcc766.txt) | improve leader |
| Approx-SVP | 60 | 93 / 22 | 2106 | 2,090 | [4,369,625](vectors/93-22/4369625-0e4231d819ec73d9.txt) | improve leader |
| Approx-SVP | 64 | 160 / 21 | 2188 | 2,150 | [4,623,936](vectors/160-21/4623936-6ffac1cd1a0230b8.txt) | improve leader |
| Approx-SVP | 66 | 67 / 24 | 2198 | 2,192 | [4,805,703](vectors/67-24/4805703-df685f928cf5f9e8.txt) | improve leader |
| Approx-SVP | 70 | 71 / 4 | 2257 | 2,255 | [5,083,813](vectors/71-4/5083813-7c3a32cc64e7a1c4.txt) | improve leader |
| Approx-SVP | 128 | 256 / 1 | 3652 | 3,646 | [13,293,838](vectors/256-1/13293838-c5d190043d36e896.txt) | improve leader |
| Approx-SVP | 196 | 197 / 0 | Vacant | 30,396 | [923,913,871](vectors/197-0/923913871-794119b09041c612.txt) | fill vacancy |
| Approx-SVP | 198 | 199 / 0 | Vacant | 31,409 | [986,526,596](vectors/199-0/986526596-1ad8649a170aa032.txt) | fill vacancy |
| Approx-SVP | 220 | 253 / 0 | Vacant | 89,758 | [8,056,569,317](vectors/253-0/8056569317-391f187b04d0e21b.txt) | fill vacancy |
| Approx-SVP | 222 | 223 / 0 | Vacant | 84,578 | [7,153,409,349](vectors/223-0/7153409349-1127689c0d31a500.txt) | fill vacancy |
| Approx-SVP | 224 | 339 / 0 | Vacant | 86,508 | [7,483,642,691](vectors/339-0/7483642691-d31c14498f56393b.txt) | fill vacancy |
| Approx-SVP | 226 | 227 / 0 | Vacant | 89,020 | [7,924,599,136](vectors/227-0/7924599136-165781148802455e.txt) | fill vacancy |
| Approx-SVP | 228 | 229 / 0 | Vacant | 87,792 | [7,707,466,106](vectors/229-0/7707466106-57e26cb3685f4024.txt) | fill vacancy |
| Approx-SVP | 238 | 239 / 0 | Vacant | 94,234 | [8,880,062,508](vectors/239-0/8880062508-818306adcaae8d26.txt) | fill vacancy |
| SVP | 52 | 53 / 5 | Vacant | 1,776 | [3,154,590](vectors/53-5/3154590-176be15be7bf74da.txt) | fill vacancy |
| SVP | 54 | 81 / 8 | 1937 | 1,901 | [3,612,681](vectors/81-8/3612681-9785510ce449ca04.txt) | improve leader |
| SVP | 56 | 87 / 1 | 1941 | 1,881 | [3,539,441](vectors/87-1/3539441-a833a3f4025f5faf.txt) | improve leader |
| SVP | 58 | 118 / 3 | Vacant | 1,997 | [3,986,716](vectors/118-3/3986716-c798811402036c7f.txt) | fill vacancy |
| SVP | 60 | 93 / 1 | 2015 | 1,859 | [3,455,647](vectors/93-1/3455647-d9dc794ead066e46.txt) | improve leader |
| SVP | 64 | 160 / 4 | 2038 | 1,975 | [3,899,973](vectors/160-4/3899973-d07f03859ba30ae1.txt) | improve leader |
| SVP | 66 | 67 / 2 | 2191 | 2,105 | [4,431,322](vectors/67-2/4431322-05cd21338c571bf0.txt) | improve leader |
| SVP | 70 | 71 / 2 | Vacant | 2,234 | [4,992,331](vectors/71-2/4992331-b26bb26b766a32b0.txt) | fill vacancy |

The dimension CSV also gives the shortest archived project result that routes to each hall. A shorter research observation can differ from the designated manual entry.

## Capture dates

- SVP, [2026-12-17T13:42:51.794280+00:00](snapshots/495e29a9c6b858a1fc10dd57138234c9af9acaf98c18f6f646347108a76444af.json.gz)
- Approx-SVP, [2026-12-17T13:42:52.578861+00:00](snapshots/495e29a9c6b858a1fc10dd57138234c9af9acaf98c18f6f646347108a76444af.json.gz)
