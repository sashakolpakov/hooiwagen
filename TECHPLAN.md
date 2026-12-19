# Hooiwagen technical plan

Started 19 December 2026. Use this file to track performance ideas, measurements and decisions for the community's reporting tools. The first target is the read-only Hall and certified-minima summary. Search, mathematical verification and benchmark scores stay outside this work.

## What to measure

Measure the CPU time a user spends producing one correct report. Also record elapsed time, peak resident memory, machine and software versions, inputs, process count and any cost paid before starting the clock. Include energy in joules when a meter can isolate the workload. Mark unavailable measurements explicitly. Report CPU-hours saved for a stated number of reports. Use measured run counts before quoting savings on a shared host.

## Work list

| ID | State | Idea | How to decide |
|---|---|---|---|
| T01 | Adopted | Avoid repeated SQL work in the registry census. | Compare the full read-only command with the same two database snapshots. Require identical report bytes and unchanged databases. |
| T02 | Adopted | Add repeatable resource measurements for reports. | Run in fresh processes, alternate the order of the two versions and keep the individual timings. |
| T03 | Opt-in | Memory-map read-only storage where copying is expensive. | Compare CPU, page faults and memory for large reports. Check that replacing a database during a read is still detected. |
| T04 | Proposed | Reuse a worker for repeated administrative requests. | Measure startup separately. Check that each request sees the intended snapshot and closes stale handles. |
| T05 | Profiled | Update changed registry records incrementally. | Compare against full rebuilds after additions, revisions and removals. Test rollback if a write fails. |
| T06 | Profiled | Cache validation of unchanged archive files. | Key by content digest, validation version and dependencies. Test invalidation and preserve independent full verification. |
| T07 | Proposed | Try compiled routines for expensive report formatting or data conversion. | Profile first. Include conversion time and keep the portable implementation for output comparisons. |
| T08 | Proposed | Evaluate SIMD or assembly for a measured bottleneck in bulk data processing. | Compare against optimized library code on the intended CPU. Check unsupported CPUs and small or irregular inputs. |
| T09 | Profiled | Index submission history by entry ID for generator reports. | Check CSV bytes and summary counts, include index construction and measure the full refresh before adoption. |

## How to maintain this file

Give new ideas an ID. Before changing code, record the bottleneck and define what a successful test must preserve. For each comparison record the revision, environment, command, cost boundaries, result and next decision. Keep negative results. Update the state when evidence changes. Time spent on reporting cannot be credited to the algorithms that produced the scores.

## Change log

### 19 December 2026 · T01 and T02

The first profile found that the reporting queries repeated dimension lookups and computed Hall counts more than once. The revised census groups qualifying records in one pass, reads the standings once and uses the existing index to check whether a trial score occurs on the same input. Both Halls can include the same input. The combined count still takes their distinct union.

The [full report comparison](code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-19/registry-summary.json) used six pairs of runs. Every pair used less CPU with the revised report. Median CPU time fell by **72.03%**, equivalent to about **0.59 CPU-hours per 1,000 reports** at this workload. The revised default is in [registry_summary.py](code/experiments/coefficient-prime-panels/darmstadt/submissions/registry_summary.py). The improvement applies to producing the report. It gives no estimate of solver performance or total remote savings.

### 19 December 2026 · T03

The [second comparison](code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-19/registry-mmap.json) used the revised code for both arms. Requesting a 128 MiB SQLite mapping for the read-only Hall database saved another **25.91%** in median report CPU time in this comparison. Median peak resident memory more than doubled, so mapping stays optional. Use `python3 registry.py summary --mmap` only where this tradeoff fits. Both modes still detect replacement of either database during a report.

### Measurements and limits

| Six pairs per comparison | CPU seconds | Elapsed seconds | Peak RSS, MiB | Minor faults | Major faults |
|---|---:|---:|---:|---:|---:|
| T01 prior code | 2.948 | 7.685 | 52.70 | 4,408.5 | 44 |
| T01 revised default | 0.824 | 2.013 | 48.47 | 4,141 | 44.5 |
| T03 revised, flag off | 0.801 | 1.800 | 49.82 | 4,221 | 44 |
| T03 revised, flag on | 0.593 | 1.237 | 105.97 | 7,804.5 | 45.5 |

Values are medians of six fresh processes per row. All 24 final runs produced exactly the same bytes and kept both database hashes unchanged. An additional comparison on 100 randomized small fixtures also matched. Regression tests cover inputs shared across Halls, empty Halls, teaching examples, duplicate acquisitions, exact minimum matches and mid-read replacement. Earlier exploratory timings varied with host load. The two linked records measure the final code.

Local host with Apple M5, 24 GiB RAM, macOS 26.4.1, Python 3.14.6 and SQLite 3.53.4. One low-priority process ran at a time on a busy machine. CPU seconds include user and system time. Peak RSS includes resident file-backed pages and can overstate private allocation. No energy meter was available. Remote throughput and electricity savings are unmeasured.

The fixed input was the registry at `a242c631b333b78e50de555a2e3fdf96f0435b3f`, with 27,209 signed records and 5,047 trial rows. The full output SHA-256 was `f86ad06e3dad1702f9ebf6dfe0086e143514517ef75b4e710080444a3aa509de`.

## Reproduce the measurements

Both comparisons use the complete `summary --gains --theory` command on the same frozen inputs. The [measurement script](code/experiments/coefficient-prime-panels/darmstadt/submissions/measure_summary.py) runs on macOS and Linux. It launches one Python process at a time, alternating which version goes first. Each pair includes one execution of each command. The reported medians include startup, reading both databases, verifying archived evidence, hashing both databases, formatting and writing the report to a temporary file. Source preparation, building the databases, and the timing harness's own checks are outside the child clocks.

Run these commands from the root of this registry branch. The first command creates a separate, trusted baseline checkout. If that revision is already available locally, point `previous` to it and skip the checkout. Keep the input directory fixed during comparisons.

```sh
previous="$(mktemp -d)/baseline"
git worktree add --detach "$previous" a242c631b333b78e50de555a2e3fdf96f0435b3f
reports=code/experiments/coefficient-prime-panels/darmstadt/submissions
nice -n 15 python3 -B "$reports/measure_summary.py" --baseline "$previous/$reports" \
    --store "$previous/$reports" --pairs 6 --gains --theory
nice -n 15 python3 -B "$reports/measure_summary.py" --compare-mmap \
    --store "$previous/$reports" --pairs 6 --gains --theory
```

The first comparison changes the reporting code. The second keeps the revised code fixed and varies only the `--mmap` request. SQLite may cap or disable mapping. Use the two paired comparisons independently because system load can change. No cache flush or remote machine is required.

Each JSON record contains the run order, wall and CPU seconds, peak process RSS in bytes, minor and major page faults, host details, and SHA-256 digests of both databases, the reporting modules and the identical output. The report itself checks the theory evidence against its stored digests. The harness rejects empty or unequal outputs and stops on changed database or measured module hashes. The registry summary separately checks for atomic replacement of either database during a read.

## Next decision

Measure the fraction of time spent on repeated report startup before taking up T04. For T05 and T06, first quantify how much of an administrative refresh is unchanged and test a complete rebuild against any incremental result. Keep T07 and T08 on hold until a profile identifies CPU-heavy formatting or data conversion that the existing libraries do not handle efficiently.

## 19 December 2026 · Administrative profiles

A T04 trial with four consecutive reports can measure startup cost. It cannot establish how often production requests arrive together. Measure grouping offline from an operator-supplied sequence of start and finish times for one report stream. Declare the idle limit, count overlapping requests separately and test the exact limit. Keep the CLI read-only and do not introduce a worker or collect usage by default.

For T05, profile a full administrative refresh on a disposable export of `0263f8c10`. Look for repeated scans of unchanged records. Before adopting an incremental path, compare complete generated files and database contents after additions, revisions and removals. Preserve order, reject invalid data and simulate a failed write before publication. For T06, measure the cost of rechecking archived receipt bytes separately. Require changed content, references, dependencies and check versions to invalidate any reused result. Keep independent verification available. Exclude search, mathematical checks and benchmark scores from the changes.

### T04 · Measure request frequency offline

The [request grouping tool](code/experiments/coefficient-prime-panels/darmstadt/submissions/measure_request_groups.py) reads one stream of administrative requests from a UTF-8 CSV. Use the header `start_s,finish_s` and nonnegative decimal seconds from one clock. Sort by start time. Choose the maximum idle time before looking at the results.

```sh
reports=code/experiments/coefficient-prime-panels/darmstadt/submissions
python3 -B "$reports/measure_request_groups.py" --idle-seconds 1 /path/to/stream.csv
```

A gap of exactly one second stays in the same group in this example. A start before the latest finish breaks the group. The tool counts all requests in that chain of overlaps separately, including the first. The JSON gives the distribution of sequential group sizes, the number of groups of at least four and the number of requests they contain. It omits the input timestamps. We have no production stream here, so the frequency remains unknown.

### T05 and T06 · Reproduce the refresh profile

Run the [refresh profiler](code/experiments/coefficient-prime-panels/darmstadt/submissions/profile_refresh.py) from this checkout on a trusted Git revision. It exports that revision’s submissions directory to temporary storage, imports the exported registry code and performs each operation in a fresh Python process. Allow space for the export and its staged database.

```sh
reports=code/experiments/coefficient-prime-panels/darmstadt/submissions
nice -n 15 python3 -B "$reports/profile_refresh.py" --revision 0263f8c10b46b93dcdc9f8a92c5e1fad6445c9bb --runs 2
```

The T05 clock covers `registry.refresh()` on an unchanged archive. It includes reading the catalog, rebuilding SQLite, generating the reports and writing the review packages. It excludes intake, the separate full audit in `registry.py rebuild`, interpreter startup, probe setup, Git export and comparison of output hashes. Timers charge each interval to the innermost instrumented function. The times shown for `registry.refresh` and `registry.make_database` in the stage list are what remains after subtracting nested stages. The parent compares every top-level file and every file under `ready/` with the export after each refresh. This catches added and missing files as well as changed bytes within that scope.

T06 runs in a separate child. It loads the catalog and identifies unique receipt references before starting either timer. One pass reads each file, decodes it and checks the resulting SHA-256 against the reference. The other pass reads each stored file and computes a digest, a cost that would remain even with a warm content cache. The order alternates. The stored digest alone cannot establish receipt validity. Neither pass measures cache lookup, invalidation or update costs. Do not add the T06 timings to the refresh profile.

Peak RSS and page faults cover each whole child up to collection, including imports and preparation. Timings include instrumentation. The probes run sequentially within each tool. The refresh and query profilers overlapped on a busy machine at low priority with no cache flush. Energy is unavailable.

### T09 · Profile generator report queries

The exploratory function profile put CSV generation and the whole-list summary among the largest costs. On `0263f8c10`, SQLite's query plans for `generator_standings` and `generator_only_results` show correlated scans of the submission event history. Test the cost of looking up events by entry ID on private in-memory copies of the published database. Keep the original SQL and ordering. Compare the complete generator CSV against the published bytes and the summary count against the number of CSV records. Alternate the order, time index construction separately, retain the plans and check that the original database is unchanged. This diagnostic leaves the shipped schema unchanged.

To reproduce T09, export only the frozen database and generator report. The [query profiler](code/experiments/coefficient-prime-panels/darmstadt/submissions/profile_generator.py) opens the published database read-only and copies it into memory before each timed comparison.

```sh
reports=code/experiments/coefficient-prime-panels/darmstadt/submissions
store=$(mktemp -d)
git archive "0263f8c10:$reports" entries.sqlite3 GENERATOR-ONLY.csv | tar -xf - -C "$store"
nice -n 19 python3 -B "$reports/profile_generator.py" --store "$store" --pairs 2
```

Each arm starts a fresh child. Its timers cover building the optional index, selecting and formatting the full CSV, and fetching the count for the summary. Interpreter startup, database backup, comparison with the published CSV and query plan capture fall outside those timers. RSS and faults include the entire child through sampling. The parent checks both input files and profiling sources for changes. The JSON retains the individual measurements and the SQLite query plans.

### Measurements and decision

On the Apple M5 with macOS 26.4.1, Python 3.14.6 and SQLite 3.53.4, both [full refresh profiles](code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-19/registry-refresh-profile.json) reproduced all **127 checked files** on the 27,209-row export. Together the nine CSV calls and the whole-list summary consumed **50.8% and 48.6%** of refresh CPU. The three instrumented row loads took 0.71 and 0.67 CPU seconds. The script ran with a local copy of `measure_summary.py` containing additional timing options. Its two imported functions, `hashes` and `cpu_name`, matched the committed revision. The record retains the measured file digest.

| Refresh | Total CPU s | Elapsed s | Peak RSS MiB | CSV CPU s | Whole-list summary CPU s | Classification CPU s |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 62.47 | 252.42 | 448.53 | 20.60 | 11.12 | 10.24 |
| 2 | 49.80 | 140.02 | 482.70 | 15.68 | 8.51 | 7.99 |

For the 5,466 distinct receipt references, the full checks took 0.941 and 0.507 CPU seconds. Hashing the stored files took 0.293 and 0.392 CPU seconds. The small and variable difference leaves little room for T06 on this workload. Keep independent validation and defer a receipt cache.

In the [two T09 pairs](code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-19/registry-generator-profile.json), the published plan scanned the submission history twice for the CSV and once for the count. Adding an in-memory index on `submission_events(entry_id)` changed all three to covering index lookups. All four executions reproduced the published CSV byte for byte and returned the same count of 35. The database and CSV hashes stayed unchanged.

| Pair | Schema | Index CPU s | CSV CPU s | Count CPU s | Combined elapsed s | Peak RSS MiB |
|---|---|---:|---:|---:|---:|---:|
| 1 | Published | — | 16.532 | 7.467 | 76.69 | 162.09 |
| 1 | Test index | 0.003 | 0.930 | 0.435 | 4.37 | 162.56 |
| 2 | Test index | 0.003 | 0.961 | 0.481 | 4.98 | 162.91 |
| 2 | Published | — | 16.110 | 10.232 | 104.38 | 162.05 |

Median combined CPU time for **these two report operations** fell from **25.170 to 1.407 seconds** including index construction, a 94.41% reduction. At those rates, 1,000 repetitions of the same two operations would save 6.60 CPU-hours. We have no measured production volume or estimate for a complete indexed refresh.

Test T09 in an isolated end-to-end refresh before changing the published schema. Compare every report and the logical database contents on a second snapshot, measure database size and write costs, and include the rollback and change cases above. The production refresh, audit and summary commands remain unchanged.
