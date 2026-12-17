# Darmstadt submission registry

[Hall of Fame database](entries.sqlite3) · [Certified minima database](certified-minima.sqlite3) · [Hooiwagen campaign on project inputs](WHOLE-LIST.md) · [Coverage of every dimension and hall](HALL-DIMENSIONS.csv) · [All-run project archive](Darmstadt-Review.zip)

In the dimension sheet, `rank_trial_documented` covers both halls at that dimension. `native_entry_id` identifies a pending result on a project input for that particular hall. `native_index`, `native_seed`, and `native_score` identify its fixture and display score. `native_also_stock` records a matching stock return up to sign, and `native_receipt_sha` identifies the method evidence in the archive. The [credited list](HOOIWAGEN-ENTRIES.csv) also includes transformations of published vectors.

The hall database tracks eligibility, attribution and standings. The certified minima database records the exact shortest squared length for a particular organizer input. Its `minima` table has one row per original HNF and stores a signed witness. The `certificates` table records the producing method, and `certificate_sources` identifies the reviewed evidence. A proved minimum can have an unknown number of shortest vectors. In that case `signed_shell_count` is NULL. A complete first shell lists all signed shortest vectors in `shell_words`.

To check archived hall vectors against established minima, open `entries.sqlite3` in this directory and run

```sql
ATTACH DATABASE 'certified-minima.sqlite3' AS proofs;
SELECT m.rank, m.conductor, m.seed, m.minimum_q, m.signed_shell_count, e.vector_file
FROM proofs.minima AS m
JOIN entries AS e ON e.hnf_sha = m.hnf_sha AND e.q = m.minimum_q
ORDER BY m.rank DESC, m.conductor, m.seed, e.id;
```

Running `python3 registry.py rebuild` regenerates both databases from their local records. Running `python3 registry.py verify` checks signed membership, proof-source hashes and the saved minima index. Full-minimum claims enter through the [reviewed certificate manifest](certified-minima/minima.jsonl). A new hall posting only updates standings.

Every archived result has its own signed coefficient file. A shorter vector adds an entry to the history. The repository also keeps the full organizer input, the exact squared norm, the first HNF expansion coefficient, method, attribution, a byte-for-byte source receipt and recorded organizer status. The catalog and signed files are portable between checkouts. Python 3.10 or later on macOS or Linux is sufficient.

The `benchmark_trials` table records Hooiwagen searches from original inputs and from verified prepared bases, including incomplete runs and completed searches with zero qualifying vectors. Filter on `batch LIKE 'hooiwagen-closed-ball%' OR batch = 'hooiwagen-full-minimum-prepared'` for measured CPU and elapsed time, signed return counts and receipt paths. Paths are relative to the dated CSV and hashes cover the uncompressed bytes. [Per-input timing records](benchmark-runs/2026-12-17/hooiwagen-closed-ball.csv) · [Signed results and scoring scope](benchmark-runs/2026-12-17/hooiwagen-readouts/project-results.md)

## Every public entry and every dimension

[Local standings, highest rank first](LOCAL-STANDINGS.csv) · [Credited results](Darmstadt-Credited-Review.zip) · [Alternate inputs](ALTERNATE-INPUTS.csv)

[Exact improvements with tied display](EXACT-LENGTH-TIES.csv) gives one verified vector per hall and dimension where the exact length beats the leader with the same displayed score. SQLite's `exact_length_witnesses` table retains every such signed result with its input, source group, receipt, entrant credit and public comparison. [Generator-only candidates](GENERATOR-ONLY.csv) lists the strongest archived project result for each hall and dimension where the official generator returned the original input but neither the download menu nor the captured halls list that dimension. The generator sheet also identifies the best result with verified Hooiwagen acquisition for each such slot. Both reports are separate from the strict two-hall standings.

The SQLite view `local_standings` selects one result per hall and dimension. Hooiwagen entries require a documented acquisition or a verified transformation of a credited source. The [method evidence](method-credit.csv) records the reason for each vector’s classification. The entry list marks `also_stock` when stock provenance is documented for either sign of the vector on the same input. Each standings row retains the official leader and exact squared length. For results from published vectors, `candidate_donors` identifies the original entrant, signed source and archived posting. Stock-only results remain available in `all_run_standings` and the all-run project archive. The alternate-input CSV lists substitutes for slots in that archive.

This query lists improved and newly filled slots in descending rank.

```sql
SELECT hall, rank, official_score, local_score, local_source, attribution
FROM local_standings WHERE result IN ('beats leader', 'fills vacancy')
ORDER BY rank DESC, hall;
```

[Whole-list assessment](WHOLE-LIST.md) · [One row per public posting](ALL-POSTINGS.csv) · [Vacancies, leaders and candidates by dimension](HALL-DIMENSIONS.csv) · [SQLite database](entries.sqlite3)

The posting sheet includes the original signed vector path, exact squared length, displayed score, entrant, index, seed and dated source. It compares each posting with our best eligible result from the identical input and with our best across that dimension. The dimension sheet covers the union of the [advertised download ranks](organizer-catalog/dimensions.csv) and both captured halls. In either sheet, a populated `hooiwagen_entry_id` links to the qualifying dimension result and its signed vector. In the dimension sheet, `hooiwagen_leads_on_public_hall` identifies an existing leader by matching the posted signed vector, its Hooiwagen acquisition evidence and the entrant named in selection.json. A slot can have both a published lead and a pending improvement. On the posting sheet, `hooiwagen_same_input` indicates whether that result uses the posting’s exact index and seed. Filter `posting_count` to zero to include vacancies with no candidate. The `project_` columns use recorded project runs. The `derived_` columns report signed transformations of credited public vectors. New manifests can declare that provenance using `source_group` equal to `project` or `public_derived`.

Run `python3 refresh_halls.py` to fetch both halls, validate their signed payloads and refresh this database and its reports. The reader checks both pages again before import. A separate dated snapshot preserves the entries and original labels. A new public input with no archived HNF remains in the posting sheet with membership marked `awaiting HNF`. To verify it, include the official HNF using the fixture-directory option. Captured data can also be replayed with `python3 registry.py sync-standings /path/to/capture --fixture-dir /path/to/hnfs`.

```sql
SELECT hall, rank, review_index, review_seed, public_score, review_score, review_reason
FROM dimension_opportunities
WHERE review_entry_id IS NOT NULL ORDER BY hall, rank;

SELECT hall, position, entrant, public_score, project_same_input_q, project_dimension_q
FROM current_public_entries WHERE project_in_dimension = 'strict improvement'
ORDER BY hall, position;
```

Exact squared lengths are decimal strings to accommodate large integers. For an integer sort, order by their string length and then the string. `organizer_postings` retains the signed payloads from every capture. `hall_comparisons` gives the normalized per-source comparisons. The [run inventory](benchmark-runs/2026-12-17/README.md) records completed and guarded attempts on every listed fixture and all 60 fresh inputs.

## Manual review across both halls

[Darmstadt-Review.zip](Darmstadt-Review.zip) contains a signed form vector and an individual instruction sheet for each pending designated result. Open START-HERE.txt inside the ZIP. The target hall is a review label. Use the exact organizer index and seed on each sheet. Some ranks have two different seeds for the two halls.

The package requires a saved capture of the target hall and a documented ideal-use declaration. It includes a designated entry if its dimension was vacant or if both its squared length and rounded display score beat every listing in that dimension. The exporter checks the signed vector and its negative against all archived postings and recorded submission events on the same input. An earlier recorded action keeps that vector out of automatic repackaging. Source attribution, the capture timestamp and source hashes accompany each result. The separate three-file seed-one package includes already-listed archive copies.

## Update after a run

From this directory, run one of these commands. Each import updates the SQLite database, the index and both manual ZIP files in this directory.

```sh
python3 registry.py add /path/to/signed-word.json --index 256 --seed 1 --method "Description of the run" --attribution Hooiwagen --ideal-use yes --disposition candidate
python3 registry.py sync /path/to/new-entries.jsonl
python3 registry.py harvest /path/to/plan-followthrough
python3 registry.py sync-campaign /path/to/leaderboard-campaign
```

For continuous intake, run `python3 registry.py watch` in this directory. It checks the inbox every ten seconds. Each manifest is imported in full. A malformed manifest or a missing source file stays pending while other producers’ valid manifests enter the database and submission packages. The watcher retries pending files and rebuilds the packages from the ledger after an interrupted refresh. A producer can publish a finished manifest by renaming it from a temporary filename into the inbox. Stop the watcher with Ctrl-C.

Run `python3 refresh_halls.py --watch-interval 14400` to check the official standings every four hours. It downloads the two hall pages, compares them with the latest capture, and fetches signed postings when either table changes. Both watchers write to the local registry.

A producer can write a JSON object per line and invoke `sync` as its last step. `sync` with no arguments reads JSON and JSONL files in [inbox](inbox/). Relative file paths resolve against the incoming manifest. For a single file, the add command accepts bracketed form text or a JSON object with a word array. Supply either the integer array `word` or a `vector_file` containing one bracketed line. Supply `hnf` on first use of an index and seed. Later imports can give its `hnf_sha` or reuse the registered fixture. Use `source` to identify the local evidence file that produced the observation.

For example, a manifest beside an existing signed rank-128 export can use this shape. Set the paths to the actual files.

```json
{"index":256,"seed":1,"q":13293838,"vector_file":"rank-128_index-256_seed-1.txt","source":"word-13293838.json","method":"Hooiwagen signed-pair correction with a 40-coordinate head after G6K BGJ1","ideal_use":"yes","disposition":"candidate","attribution":"Hooiwagen"}
```

Use `candidate` for a project entry approved for manual consideration, `research` for a measured result or public-derived transformation retained for review, and `reference` for someone else's signed result. Set `ideal_use` to `yes`, `no`, `mixed` or `unknown`. Supply `note` for the form and `link` for the method citation. A source SHA-256 or HNF SHA-256 supplied in the manifest must match the bytes read. Reimporting an unchanged observation is idempotent. The writer lock serializes overlapping imports, and a failed vector check rejects the batch before publishing its catalog.

[Producer rules](sources.json) let `harvest` read signed output files directly. The included rules cover the rank-128 seed-one corrected-pair outputs, the rank-256 deep-panel outputs and the rank-512 224-row outputs. Each producer file must identify a previously registered HNF by hash. Add a rule for a new producer format or emit the common manifest. The campaign importer reads both organizer hall snapshots, the credited review queue and the saved research batches. When original fixtures are available it catalogs each listed vector under its entrant’s name. It imports the signed outcomes of the three campaign reports, all retained paired-conductor results and signed stock or trial controls. A stage that reached its time limit adds a vector only if its receipt contains a signed output. These reference and research observations remain searchable even when the vector was already known. The queue command reports the shortest designated candidate per dimension and hall, including already-listed entries with their status. It matches posted entries by exact signed coefficients, index and seed.

## Inspect the archive

```sh
python3 registry.py queue
python3 registry.py list --rank 128 --seed 1
python3 registry.py list --rank 512 --qualified
python3 registry.py verify
python3 registry.py rebuild
python3 -m unittest -v
sqlite3 entries.sqlite3 'SELECT rank,idx,seed,q,vector_file FROM leaderboard WHERE rank=128 AND seed=1;'
```

[The ledger](catalog.jsonl) has one row per distinct organizer input and signed vector, including all supporting observations. Distinct vectors tied at the same length retain separate IDs. Signed form files live in [vectors](vectors/), [evidence](evidence/) holds the source bytes keyed by SHA-256, and [inputs](inputs/) contains the original HNF bytes compressed with gzip. The ID hashes the concatenated binary SHA-256 digests of the pinned HNF and canonical signed vector. Large squared lengths are stored as decimal strings in SQLite. The `leaderboard` view sorts them numerically using digit count and then digits. The organizer_postings table retains signed public payloads and attribution from each dated snapshot. The credited_queue view exposes the target hall for the separate review queue.

The [selection file](selection.json) identifies the inputs to consider for the manual Approx-SVP package as pairs of organizer index and seed. For each selected dimension, the shortest verified eligible candidate with a documented ideal-use declaration wins. The default selects seed one at ranks 128, 256 and 512. Credited public-derived entries in the review queue remain separate from this package. A dated match in a hall is recorded for the corresponding signed vector. Absence of a match only describes the snapshots in the archive.

Record an actual organizer action against the exact entry ID. The receipt can be the public entry URL or a response reference. Use the actual date and omit private contact details.

```sh
python3 registry.py record-status ENTRY_ID Approx-SVP submitted --date YYYY-MM-DD --receipt 'Organizer response reference'
```

[Submission events](submission-events.jsonl) preserve the status of older vectors when a replacement is found. All commands operate locally. Commit the new ledger, fixtures, vector files and regenerated views together to preserve an update in Git.

## What verification establishes

The verifier reads every row of the official evaluation-ideal HNF, checks the identity tail, the first column and the cyclotomic footer for the given index and seed. For a word with coordinates $w_i$, rows after the first have coefficients $w_1,\ldots,w_{n-1}$. The remaining coefficient must be an integer and reconstruct the first coordinate exactly. It recomputes the squared length $q=\sum w_i^2$ and verifies the strict Approx-SVP condition $q^n<n^{2n}P^2$, with $P$ the HNF determinant. The cutoff comparison uses integers throughout.

A membership and Approx-SVP receipt establishes an attained vector. A claim of a global minimum requires its own proof of exclusion at all shorter lengths. The whole-list database independently assigns the numeric hall on every registered input using exact integer powers and upper and lower rational bounds for π. The manual package additionally uses the producer’s review designation.
