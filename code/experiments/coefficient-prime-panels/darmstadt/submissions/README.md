# Darmstadt submission registry

The active hall queue contains at most one pending signed word per listed dimension and hall. It requires a reviewed acquisition from the original organizer HNF using Hooiwagen throughout. A route that uses an externally prepared basis, a supplied solver vector, or stock reduction or solving belongs in the historical results. A separate stock run can find the same word as an independently verified end-to-end run. [Active queue](Darmstadt-Review.zip) · [All dimensions and both halls](HALL-DIMENSIONS.csv) · [Campaign assessment](WHOLE-LIST.md)

Run `python3 registry.py summary` for a read-only census of both indexes, pinned by SHA-256. It counts signed words and original inputs once across the two databases, reports source receipts and timed trials separately, and shows how many ready vectors attain a certified minimum on their exact input. Add `--gains` to rank all same-input improvements and all pending dimension-leader replacements by percentage reduction in Euclidean length. Each comparison uses the strongest current posting in its scope. Use `python3 registry.py --store /path/to/submissions summary` for another checkout.

Run `python3 registry.py summary --theory` for the [rank-320 tensor checks](benchmark-runs/2026-12-17/stock-free-hall/ANALYSIS.md#tensor-coordinates-under-the-original-euclidean-norm) and the five supplied-label checks at ranks 320, 512 and 1,024. Combine it with `--gains` to read them alongside the measured score differences. The report matches the archived evidence hashes, input identities, cutoffs, clocks and ten supplied examples against the Hall database. It reads the evidence as data and runs no proof or search code. A missing receipt or mismatched record stops the report. These follow-up checks contributed zero new scores. See [the introduction, pages 8–9](https://github.com/sashakolpakov/hooiwagen/blob/54b06cad1172f1fc930cd8fa60d548bf6c63b4ce/manuscripts/tensors-and-torsors/main.pdf#page=8) for how to interpret the claims.

For Hall comparisons, count only dimensions that appear in the organizer’s download menu or either captured Hall. `registry.py summary` applies that rule to both the standings and the qualifying word counts. The underlying archive retains generator-only examples for teaching. To reproduce the Hall selection from [STRICT-CAMPAIGN.csv](STRICT-CAMPAIGN.csv), keep rows whose `dimension_origin` is `download` or `posted`. A different seed at a listed dimension still counts.

The summary also checks archival coverage for listed `hooiwagen-stock-free/*` trials. Each reported best score counts once per trial and hall. A match requires a signed entry on the same original HNF with the same squared length. Different words can have equal length. Use the original signed receipt to check identity and the acquisition review to establish credit.

## Reporting cost

The default summary groups repeated reads of the Hall standings and qualifying records. On a machine with spare memory, `python3 registry.py summary --gains --theory --mmap` requests up to 128 MiB of read-only mapping for the Hall database on that connection. SQLite may limit or disable the mapping. Both paths check the snapshot identities and hash both databases.

For a local comparison on macOS or Linux use `python3 measure_summary.py --compare-mmap --pairs 6 --gains --theory`. It writes JSON to standard output and stops if report bytes or inputs change. Use a fixed store during measurements. The [technical plan](../../../../../TECHPLAN.md) records the measured tradeoffs, reproducibility instructions and open ideas.

To measure startup, use `python3 measure_summary.py --compare-startup 4 --pairs 6 --gains --theory`. Each pair compares four fresh CLI processes with four calls to the same command in one process. The JSON gives costs per report, the highest child RSS in each group, and the individual child and request timings. The shared interpreter exits after each group. Every request reopens both databases.

## Database commands

The registry maintains two databases with separate commands. Run them from this directory.

| Task | Database | Rebuild | Verify |
|---|---|---|---|
| Hall standings, acquisition reviews and manual kits | [entries.sqlite3](entries.sqlite3) | `python3 registry.py rebuild` | `python3 registry.py verify` |
| Certified minima and complete signed shells | [certified-minima.sqlite3](certified-minima.sqlite3) | `python3 registry.py rebuild-minima` | `python3 registry.py verify-minima` |

In the dimension sheet, `strict_reviewed_qualifiers` counts distinct signed words with a reviewed end-to-end acquisition routed to that slot. `strict_pending_entry_id`, `strict_pending_q`, `strict_pending_score` and `strict_pending_comparison` identify the selected improvement or vacancy. `rank_trial_documented` records historical project-method trials at the dimension across both halls, including prepared-input trials. The `native_*` columns retain the earlier project-input comparisons. `native_also_stock` records an independently documented stock return up to sign, and `native_receipt_sha` identifies the method evidence. [Historical entries and credit](HOOIWAGEN-ENTRIES.csv)

The hall database tracks eligibility, attribution and standings. The certified minima database records the exact shortest squared length for a particular organizer input. Its `minima` table has one row per original HNF and stores a signed witness. The `certificates` table records the producing method, and `certificate_sources` identifies the reviewed evidence. A proved minimum can have an unknown number of shortest vectors. In that case `signed_shell_count` is NULL. A complete first shell lists all signed shortest vectors in `shell_words`.

To check archived hall vectors against established minima, open `entries.sqlite3` in this directory and run

```sql
ATTACH DATABASE 'certified-minima.sqlite3' AS proofs;
SELECT m.rank, m.conductor, m.seed, m.minimum_q, m.signed_shell_count, e.vector_file
FROM proofs.minima AS m
JOIN entries AS e ON e.hnf_sha = m.hnf_sha AND e.q = m.minimum_q
ORDER BY m.rank DESC, m.conductor, m.seed, e.id;
```

Hall verification checks the archived HNFs, signed coefficients, squared lengths and source hashes. Minimum verification rechecks the proof archive and compares its rebuilt index with the saved minimum database. The reviewed certificate manifest supplies new minimum claims. [Certificate manifest](certified-minima/minima.jsonl)

Every archived result has its own signed coefficient file. A shorter vector adds an entry to the history. The repository also keeps the full organizer input, the exact squared norm, the first HNF expansion coefficient, method, attribution, a byte-for-byte source receipt and recorded organizer status. The catalog and signed files are portable between checkouts. Python 3.10 or later on macOS or Linux is sufficient.

The `benchmark_trials` table records Hooiwagen searches from original inputs and from verified prepared bases, including incomplete runs and completed searches with zero qualifying vectors. Filter on `batch LIKE 'hooiwagen-closed-ball%' OR batch = 'hooiwagen-full-minimum-prepared'` for measured CPU and elapsed time, signed return counts and receipt paths. Paths are relative to the dated CSV and hashes cover the uncompressed bytes. [Per-input timing records](benchmark-runs/2026-12-17/hooiwagen-closed-ball.csv) · [Signed results and scoring scope](benchmark-runs/2026-12-17/hooiwagen-readouts/project-results.md)

The phase reader’s direct-input results are in `reader_intake_fixtures`. The posting and dimension sheets show actual invocations, completed calls and signed outputs. For advertised inputs, `reader_catalog_members` distinguishes actual calls from rows checked only for input range. The separate closed-ball worker’s setup outcomes are in `reader_setup_diagnostics`. A rejected input never counts as a completed search. A repeated public fixture has the same result on every corresponding posting. [Per-posting results](ALL-POSTINGS.csv) · [Per-dimension results](HALL-DIMENSIONS.csv) · [Independent archive-member verification](benchmark-runs/2026-12-17/literal-hnf-reader/catalog-independent.json) · [Per-archive receipts](benchmark-runs/2026-12-17/literal-hnf-reader/catalog-receipts.json.gz)

The [stock-free hall runs](benchmark-runs/2026-12-17/stock-free-hall/README.md) use the project’s own exact Gram preparation before the coefficient-phase and integer vector searches. This path accepts the original organizer inputs. Query `benchmark_trials` with `batch GLOB 'hooiwagen-stock-free/*'` for measured preparations and bounded searches, including runs with no qualifying return. In the dimension sheet, `stock_free_trials_at_rank` counts a physical run once per rank and repeats that count on both hall rows.

## Every public entry and every dimension

[Historical local standings, highest rank first](LOCAL-STANDINGS.csv) · [Credited results](Darmstadt-Credited-Review.zip) · [Alternate inputs](ALTERNATE-INPUTS.csv)

[Exact improvements with tied display](EXACT-LENGTH-TIES.csv) gives one verified vector per hall and dimension where the exact length beats the leader with the same displayed score. SQLite's `exact_length_witnesses` table retains every such signed result with its input, source group, receipt, entrant credit and public comparison. [Generator-only candidates](GENERATOR-ONLY.csv) lists the strongest archived project result for each hall and dimension where the official generator returned the original input but neither the download menu nor the captured halls list that dimension. The generator sheet also identifies the best result with verified Hooiwagen acquisition for each such slot. A value of 1 in `hooiwagen_end_to_end_reviewed` means the full acquisition of that signed result has a stock-free review. The text for the organizer’s optional notes field is stored in `observations.form_note`. The generator sheet includes it alongside the reviewed vector. Both reports are separate from the strict two-hall standings.

The historical view `local_standings` selects one result per hall and dimension under the earlier method-credit rules. Those rules include Hooiwagen readouts on stock-prepared bases and verified transformations of published vectors. The [method evidence](method-credit.csv) records the reason for each vector’s classification. The entry list marks `also_stock` when stock provenance is documented for either sign of the vector on the same input. Each standings row retains the official leader and exact squared length. For results from published vectors, `candidate_donors` identifies the original entrant, signed source and archived posting. Stock-only results remain in `all_run_standings`. The alternate-input CSV records substitutes for slots in that historical comparison.

The end-to-end review queue includes a copy-ready submission comment in
[STRICT-CAMPAIGN.csv](STRICT-CAMPAIGN.csv) and both review exports. It keeps
the reviewed method description, adds the Hooiwagen repository link, and
uses measured CPU and elapsed time when a benchmark receipt matches the
reviewed source or supporting evidence on the same HNF. The comment
describes the recorded clock scope. The submission timing SHA links to
the original benchmark trial. A checked signed event can link to its
producing run's timing receipt on the same HNF. A reviewed note can
carry separate timings for preparation and the stage where the word was
found.

For listed entries, `strict_submission_comments` and the two review manifests
link each matching full-input proof by `minimum_certificate_id`. The field
`minimum_status` is `at_minimum` or `above_minimum` according to the exact
squared lengths. A blank status means the proof database has no matching
certificate for that original HNF. An SVP Hall entry can meet the organizer's
cutoff without a shortest-vector proof. The acquisition time describes the
recorded run and does not establish the cost of a separate proof.

The archive labels a dimension `online_generator` when the organizer served
its original HNF but the dimension has neither a download listing nor a captured
posting. We keep those examples for teaching. The same acquisition checks and
numerical cutoffs apply. To reproduce the manual review queue, use the query
below. It includes separate seeds at listed dimensions.
[Organizer rules](https://www.latticechallenge.org/ideallattice-challenge/#participation)
· [Direct generator receipts](organizer-catalog/generated-inputs.csv).

```sql
SELECT hall, rank, idx, seed, q, score, vector_file, submission_comment
FROM strict_submission_comments
WHERE dimension_origin IN ('download', 'posted')
ORDER BY rank DESC, hall;
```

[Certified cutoff comments](CERTIFIED-CUTOFF-COMMENTS.csv) lists the exact
organizer inputs where a certified minimum exceeds a hall cutoff. Each
row records the squared cutoff, the certified squared minimum, the gap,
and the proof record. The dual-hall review ZIP includes only the rows with
`scope = 'listed_dimension'`. The full sheet preserves the generator-only
examples as well. The Hall registry reads the separate
certified-minima SQLite index when it rebuilds. If a reviewed vector
qualifies for the other hall on that same input, its submission comment
includes the cutoff finding.

[Approx replacement obstructions](APPROX-REPLACEMENT-OBSTRUCTIONS.csv)
reports the archived originals whose Approx band starts above the
upper bound for a lower displayed score on the current capture.
The database view `approx_replacement_windows` includes every tested
original at a tracked rank. It preserves the upper bound for exact
replacements, including same-display improvements. For example, index
129, seed 6 at rank 84 has a lowest Approx squared norm of 6,067,785
under the routing rule, while the rank leader has squared norm
6,053,261. These bounds price a replacement on a specific fixture.

For the current rules and even ranks at least four, the numerical
Approx-SVP band is always nonempty. Write `D` for the covolume and `n`
for the rank. Minkowski's theorem on a cube gives a nonzero lattice
vector of length at most `sqrt(n) D^(1/n)`. The SVP length threshold is
less than half that bound, using `(n/2)! <= (n/2)^(n/2)` and `pi > 3`.
If the vector falls inside the SVP band, the least integer multiple of
its length strictly above the SVP threshold is still below the Approx-SVP
threshold `n D^(1/n)`. This is a statement about the entry thresholds.
A dimension leader may require a shorter vector. The registry requires
a verified signed vector to list a candidate.
[Organizer entry rules](https://www.latticechallenge.org/ideallattice-challenge/)

[Whole-list assessment](WHOLE-LIST.md) · [One row per public posting](ALL-POSTINGS.csv) · [Vacancies, leaders and candidates by dimension](HALL-DIMENSIONS.csv) · [SQLite database](entries.sqlite3)

For end-to-end Hooiwagen comparisons, use the `strict_` fields of `posting_campaign_standings` or its export `ALL-POSTINGS.csv`. The fields `strict_same_input_verdict` and `strict_dimension_verdict` compare each posting with the shortest reviewed word in that hall on the identical organizer HNF and across the dimension, respectively. Each comparison includes its entry ID, squared length and source hash. An unknown public HNF stays marked `awaiting HNF` for the same-input comparison. A shorter word can beat an older posting and still miss the dimension leader.

The `strict_pending_` fields identify the eligible replacement for that hall and dimension. They repeat on every posting in the slot. Count distinct slots using `HALL-DIMENSIONS.csv` to include vacancies. The older `hooiwagen_` columns preserve historical method credit, which can include stock preparation.

The posting sheet includes the original signed vector path, exact squared length, displayed score, entrant, index, seed and dated source. It compares each posting with our best eligible result from the identical input and with our best across that dimension. The dimension sheet covers the [advertised download ranks](organizer-catalog/dimensions.csv), both captured halls and [verified online-generator dimensions](organizer-catalog/generated-inputs.csv). In either sheet, `hooiwagen_entry_id` links to the historical comparison entry and its signed vector. In the dimension sheet, `hooiwagen_leads_on_public_hall` identifies an existing leader by matching the posted signed vector, its Hooiwagen acquisition evidence and the entrant named in selection.json. A slot can have both a published lead and a pending improvement. On the posting sheet, `hooiwagen_same_input` indicates whether that result uses the posting’s exact index and seed. Filter `posting_count` to zero to include vacancies with no candidate. The `project_` columns use recorded project runs. The `derived_` columns report signed transformations of credited public vectors. New manifests can declare that provenance using `source_group` equal to `project` or `public_derived`.

Run `python3 refresh_halls.py` to fetch both halls, validate their signed payloads and refresh this database and its reports. The reader checks both pages again before import. A separate dated snapshot preserves the entries and original labels. A new public input with no archived HNF remains in the posting sheet with membership marked `awaiting HNF`. To verify it, include the official HNF using the fixture-directory option. Captured data can also be replayed with `python3 registry.py sync-standings /path/to/capture --fixture-dir /path/to/hnfs`.

```sql
SELECT hall, rank, review_index, review_seed, public_score, review_score, review_reason
FROM dimension_opportunities
WHERE review_entry_id IS NOT NULL AND dimension_origin IN ('download', 'posted')
ORDER BY hall, rank;

SELECT hall, position, entrant, public_score, project_same_input_q, project_dimension_q
FROM current_public_entries WHERE project_in_dimension = 'strict improvement'
ORDER BY hall, position;
```

Exact squared lengths are decimal strings to accommodate large integers. For an integer sort, order by their string length and then the string. `organizer_postings` retains the signed payloads from every capture. `hall_comparisons` gives the normalized per-source comparisons. The [run inventory](benchmark-runs/2026-12-17/README.md) records completed and guarded attempts on every listed fixture and all 60 fresh inputs.

## Manual review across both halls

Use `python3 registry.py queue` for the pending entries in listed dimensions. The dual-hall ZIP includes a form sheet and an adjacent signed vector for each entry in that same queue. The Approx-SVP ZIP and its unpacked `ready/` directory contain the Approx-SVP subset. An empty queue produces empty manifests and guides with no form vectors. [Both halls](Darmstadt-Review.zip) · [Approx-SVP](Darmstadt-Approx-SVP.zip) · [Unpacked Approx-SVP guide](ready/START-HERE.txt)

Each acquisition review names the signed entry, its producing source receipt, the decision, the reason and a supporting receipt hash. The SQLite table `acquisition_reviews` records the status for each project source. Only `hooiwagen_only` qualifies for the active queue. An absent review has status `unreviewed`. The historical flag `also_stock` concerns the word and can refer to a different acquisition. [Acquisition reviews](acquisition-reviews.tsv)

The selected source must have a known ideal-use declaration. The vector must route numerically to a captured hall and fill a vacancy or improve the exact squared length of the leader in its target hall. A lower exact length with the same rounded score is labeled `shorter_exact_display_tied`. A distinct shorter word in the other hall on the same fixture is a separate comparison. The registry checks both signs of the same vector against historical postings and recorded submission events. Each form sheet uses the reviewed source for its method and attribution. Organizer admission is determined by the organizer.

## Update after a run

From this directory, run one of these commands. Each import updates the SQLite database, the index and both manual ZIP files in this directory.

```sh
python3 registry.py add /path/to/signed-word.json --index 256 --seed 1 --method "Description of the run" --attribution Hooiwagen --ideal-use yes --disposition candidate
python3 registry.py sync /path/to/new-entries.jsonl
python3 registry.py harvest /path/to/plan-followthrough
python3 registry.py sync-campaign /path/to/leaderboard-campaign
```

For continuous intake, run `python3 registry.py watch` in this directory. It checks the inbox every ten seconds. Each manifest is imported in full. A malformed manifest or a missing source file stays pending while valid manifests enter the hall archive. Reviewed eligible acquisitions also enter the manual kits. The watcher retries pending files and rebuilds the packages from the ledger after an interrupted refresh. A producer can publish a finished manifest by renaming it from a temporary filename into the inbox. Stop the watcher with Ctrl-C.

Run `python3 refresh_halls.py --watch-interval 14400` to check the official standings every four hours. It downloads the two hall pages, compares them with the latest capture, and fetches signed postings when either table changes. Both watchers write to the local registry.

A producer can write a JSON object per line and invoke `sync` as its last step. `sync` with no arguments reads JSON and JSONL files in [inbox](inbox/). Relative file paths resolve against the incoming manifest. For a single file, the add command accepts bracketed form text or a JSON object with a word array. Supply either the integer array `word` or a `vector_file` containing one bracketed line. Supply `hnf` on first use of an index and seed. Later imports can give its `hnf_sha` or reuse the registered fixture. Use `source` to identify the local evidence file that produced the observation.

For example, a manifest beside an existing signed rank-128 export can use this shape. Set the paths to the actual files.

```json
{"index":256,"seed":1,"q":13293838,"vector_file":"rank-128_index-256_seed-1.txt","source":"word-13293838.json","method":"Hooiwagen signed-pair correction with a 40-coordinate head after G6K BGJ1","ideal_use":"yes","disposition":"candidate","attribution":"Hooiwagen"}
```

Use `candidate` for an acquisition designated for historical manual consideration, `research` for a measured result or public-derived transformation retained for review, and `reference` for someone else's signed result. Set `ideal_use` to `yes`, `no`, `mixed` or `unknown`. Supply `note` for the form and `link` for the method citation. A source SHA-256 or HNF SHA-256 supplied in the manifest must match the bytes read. Reimporting an unchanged observation is idempotent. The writer lock serializes overlapping imports, and a failed vector check rejects the batch before publishing its catalog.

[Producer rules](sources.json) let `harvest` read signed output files directly. The included rules cover the rank-128 seed-one corrected-pair outputs, the rank-256 deep-panel outputs and the rank-512 224-row outputs. Each producer file must identify a previously registered HNF by hash. Add a rule for a new producer format or emit the common manifest. The campaign importer reads both organizer hall snapshots, the credited review queue and the saved research batches. When original fixtures are available it catalogs each listed vector under its entrant’s name. It imports the signed outcomes of the three campaign reports, all retained paired-conductor results and signed stock or trial controls. A stage that reached its time limit adds a vector only if its receipt contains a signed output. These reference and research observations remain searchable even when the vector was already known. A producer designation alone leaves an acquisition unreviewed for the end-to-end campaign.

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

[The ledger](catalog.jsonl) has one row per distinct organizer input and signed vector, including all supporting observations. Distinct vectors tied at the same length retain separate IDs. Signed form files live in [vectors](vectors/), [evidence](evidence/) holds the source bytes keyed by SHA-256, and [inputs](inputs/) contains the original HNF bytes compressed with gzip. The ID hashes the concatenated binary SHA-256 digests of the pinned HNF and canonical signed vector. Large squared lengths are stored as decimal strings in SQLite. The `leaderboard` view sorts them numerically using digit count and then digits. The organizer_postings table retains signed public payloads and attribution from each dated snapshot. The `credited_queue` view preserves historical target-hall designations.

The [selection file](selection.json) preserves historically designated Approx-SVP fixtures and the participant names used to identify posted project leads. The active kits use `strict_pending` and the originating observation recorded in the acquisition review.

Record an actual organizer action against the exact entry ID. The receipt can be the public entry URL or a response reference. Use the actual date and omit private contact details.

```sh
python3 registry.py record-status ENTRY_ID Approx-SVP submitted --date YYYY-MM-DD --receipt 'Organizer response reference'
```

[Submission events](submission-events.jsonl) preserve the status of older vectors when a replacement is found. All commands operate locally. Commit the new ledger, fixtures, vector files and regenerated views together to preserve an update in Git.

## What verification establishes

The verifier reads every row of the official evaluation-ideal HNF, checks the identity tail, the first column and the cyclotomic footer for the given index and seed. For a word with coordinates $w_i$, rows after the first have coefficients $w_1,\ldots,w_{n-1}$. The remaining coefficient must be an integer and reconstruct the first coordinate exactly. It recomputes the squared length $q=\sum w_i^2$ and verifies the strict Approx-SVP condition $q^n<n^{2n}P^2$, with $P$ the HNF determinant. The cutoff comparison uses integers throughout.

A membership and Approx-SVP receipt establishes an attained vector. A claim of a global minimum requires its own proof of exclusion at all shorter lengths. The whole-list database independently assigns the numeric hall on every registered input using exact integer powers and upper and lower rational bounds for π. The active manual kits additionally require an eligible reviewed end-to-end acquisition.
