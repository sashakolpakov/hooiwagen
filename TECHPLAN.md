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
| T05 | Proposed | Update changed registry records incrementally. | Compare against full rebuilds after additions, revisions and removals. Test rollback if a write fails. |
| T06 | Proposed | Cache validation of unchanged archive files. | Key by content digest, validation version and dependencies. Test invalidation and preserve independent full verification. |
| T07 | Proposed | Try compiled routines for expensive report formatting or data conversion. | Profile first. Include conversion time and keep the portable implementation for output comparisons. |
| T08 | Proposed | Evaluate SIMD or assembly for a measured bottleneck in bulk data processing. | Compare against optimized library code on the intended CPU. Check unsupported CPUs and small or irregular inputs. |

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
