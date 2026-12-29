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
| T04 | Measured | Reuse a worker for repeated administrative requests. | Measure startup separately. Check that each request sees the intended snapshot and closes stale handles. |
| T05 | Profiled | Update changed registry records incrementally. | Compare against full rebuilds after additions, revisions and removals. Test rollback if a write fails. |
| T06 | Profiled | Cache validation of unchanged archive files. | Key by content digest, validation version and dependencies. Test invalidation and preserve independent full verification. |
| T07 | On hold | Try compiled routines for expensive report formatting or data conversion. | Profile first. Include conversion time and keep the portable implementation for output comparisons. |
| T08 | On hold | Evaluate SIMD or assembly for a measured bottleneck in bulk data processing. | Compare against optimized library code on the intended CPU. Check unsupported CPUs and small or irregular inputs. |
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

## Repeated requests and refreshes

### 19 December 2026 · T04 test specification

Each command starts Python, imports the registry and parses the command line before reading either database. The share of CPU spent here is unknown. Measure CPU to the first summary call separately from the cost of a complete report. Compare four ordinary invocations with four calls to the same CLI in one fresh interpreter. Alternate the order across six pairs on the T01 snapshot with both optional sections enabled and mapping off. Include process startup and exit in both totals. Keep individual timings and compare CPU per report and peak process RSS. Repeat on the preceding registry revision with the same settings.

Require each report to match the ordinary command byte for byte, preserve both databases and recheck the evidence on every request. Test replacement of each database between calls and closure of connections on success and failure. Keep reuse confined to the measurement tool unless the comparison justifies a separate user-facing change. Report observed costs separately from any projected savings.

### T04 results

Starting the interpreter and reaching the first summary call took about **12.1%** of the CPU time of one fresh report on both snapshots. The median fell from 98.1 to 1.8 ms for later calls on the [original snapshot](code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-19/registry-startup-a242c631b.json) and from 101.5 to 1.9 ms on the [preceding snapshot](code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-19/registry-startup-e9d8d4a00.json). The two revisions share much of their content.

| Snapshot | Requests per process | CPU s/report | Elapsed s/report | Peak RSS, MiB | Minor faults/report | Major faults/report |
|---|---:|---:|---:|---:|---:|---:|
| a242c631b | 1 | 0.8085 | 1.814 | 51.40 | 4,191.50 | 55.75 |
| a242c631b | 4 | 0.7238 | 1.686 | 48.52 | 1,035.25 | 12.13 |
| e9d8d4a00 | 1 | 0.8364 | 2.115 | 50.75 | 4,184.00 | 61.25 |
| e9d8d4a00 | 4 | 0.7537 | 2.078 | 51.85 | 1,098.63 | 11.50 |

Each row gives the median of six groups. For each group, divide the sum of the child costs by four and use the largest child peak RSS without dividing. All 48 reports per snapshot matched its ordinary CLI bytes. Neither database hash changed. Tests also cover changed evidence with unchanged databases, mid-read replacement, new snapshots between requests and handle closure on success and failure.

Reuse took less CPU in all 12 pairs. Median CPU per report fell by **10.48%** and **9.89%** respectively. The measured differences across 24 reports per arm were 2.17 and 2.39 CPU seconds. At the median rates, 1,000 reports in groups of four would save 0.0235 and 0.0230 CPU-hours respectively. Elapsed time improved in only four pairs out of six on each input. Median peak RSS rose by 1.10 MiB on the repeat.

Keep reuse in the measurement tool. The experiment assumes four consecutive requests. We have no measured frequency of such requests in production. It used the same local Apple M5 configuration as T01 with one child at a time, low priority and no cache flush. Energy and remote savings are unavailable.

### How to repeat T04

Use the reporting modules from `0263f8c10b46b93dcdc9f8a92c5e1fad6445c9bb` with the updated [measurement script](code/experiments/coefficient-prime-panels/darmstadt/submissions/measure_summary.py) and [batch child](code/experiments/coefficient-prime-panels/darmstadt/submissions/_summary_batch.py). The records pin all seven files by SHA-256. From the checkout root, export only the two indexes and the evidence directory for each input. The measurements used the ten referenced evidence files from each revision. Exporting the entire directory also supplies those files.

```sh
reports=code/experiments/coefficient-prime-panels/darmstadt/submissions
for rev in a242c631b333b78e50de555a2e3fdf96f0435b3f e9d8d4a006cf6ef1453e58487c2e12e4a4ad4ccb
do
    store=$(mktemp -d)
    git archive "$rev:$reports" entries.sqlite3 certified-minima.sqlite3 evidence | tar -x -C "$store"
    nice -n 15 python3 -B "$reports/measure_summary.py" --compare-startup 4 \
        --pairs 6 --gains --theory --store "$store"
done
```

The baseline launches four ordinary commands sequentially. The candidate runs `registry.main()` four times in one process, parsing the arguments and flushing output each time. Both arms start fresh in every pair. The parent checks every report separately, including the first call. Preparation, parent checks and reading back the output are outside the child clocks. Child totals include the batch instrumentation, final timing record and interpreter shutdown where applicable.

The first dispatch is process CPU from startup through entry to `registry_summary()` in the batch child. Later dispatches start after the previous flush. Optional imports inside the summary count as report work. Dividing median first dispatch by median fresh CPU per report estimates the startup share. This estimate includes the probe setup. The per-request `cli_elapsed_s` starts at the call to `registry.main()`. Use the complete child totals for the comparison.

### T05 and T06 · Administrative changes

Across [three committed refreshes](code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-19/registry-refresh.md), 98.40% to 99.92% of the resulting catalog rows were byte-identical to their predecessors. Changes to existing rows affected only observations. All previously tracked evidence files survived unchanged. There were no deletions. These counts measure content reuse potential only. The full rebuild and validation paths remain unchanged.

### T07 and T08 · Formatting profile

Separate diagnostic runs on the two T04 inputs reproduced the same report hashes. The eight calls to `format_table` took about 3 ms total in each run, and the 53 calls to `_reductions` took about 1 ms total. SQLite connection `execute` calls alone accounted for 501 of 842 ms and 520 of 867 ms. These profiles include instrumentation overhead and exclude interpreter startup. Neither identified a reason to compile formatting routines or write custom SIMD code.

To repeat the profile with each T04 store, run this command from the checkout root with `reports` and `store` set as above.

```sh
PYTHONPATH="$reports" nice -n 15 python3 -B - "$store" <<'PY'
import cProfile, hashlib, io, pstats, sys, time
from contextlib import redirect_stdout
import registry

sys.argv = ['registry.py', '--store', sys.argv[1], 'summary', '--gains', '--theory']
profile = cProfile.Profile(time.process_time)
with redirect_stdout(io.StringIO()) as out:
    profile.runcall(registry.main)
print(hashlib.sha256(out.getvalue().encode()).hexdigest())
stats = pstats.Stats(profile).strip_dirs().sort_stats('tottime')
stats.print_stats(10)
stats.print_stats('format_table|_reductions|_percent')
PY
```

## Search work list (from PLAN.md)

These items support `PLAN.md`. They change what the benchmark computes, so each one records its own baseline before adoption. S01 to S05 were written when the target was rank 52; rank 52 is not in the organizer's download menu and cannot enter either Hall, so those five are superseded by S06 onward and are kept for the record. S03 was measured after all: the width is the full index, for the reason recorded in `notes/LISTED_LATTICE_CUT_WIDTH.md`. Items T01–T09 above are reporting work and are unaffected.

| ID | State | Idea | How to decide |
|---|---|---|---|
| S01 | Baseline | Capture the leader's inputs (rank 52 index 53 seed 246, and the leader inputs on ranks 56, 58, 64, 78) from the organizer generator with SHA-pinned receipts. | Each capture decompresses to the generator's stated dimension, index and seed, and its SHA is new to `inputs`. |
| S06 | Measured, closed | Run `block_profile` on the three listed power-of-two lattices (dimension 256 index 512, 512 index 1024, 1024 index 2048; each is the seed-0 member). | Width equals q0 at every interior cut. Measured on all three: dimension 256 (2^2559.9, block degrees 1 to 32), 512 (2^5119.9, degrees 2, 8, 32) and 1024 (2^10239.4, degrees 2, 8), residue 0 in every case. Also covered by the proof in `notes/LISTED_LATTICE_CUT_WIDTH.md`, which does not depend on the conductor. |
| S07 | Running | Record, for the seven listed dimensions where a Hooiwagen-method vector is behind the Approx-SVP leader (220, 222, 224, 226, 228, 238, 512), the leader's q and Hooiwagen's q for every listed lattice of that dimension. | One table in `PLAN.md`; every q traces to a registry row. |
| S08 | Running | Run the general search with exact rotation grading on listed lattices of those seven dimensions that have no search receipt. | Each returned vector verifies with `Basis.verify`; compare its squared norm with the leader before any submission. |
| S09 | Done | Recover a generator of the ideal from the HNF of one small listed lattice and count its nonzero coefficients. | The ideal is (q0, ζ_m - r) with r ≡ -q1 (mod q0), a degree-1 prime ideal of norm q0. Verified on rank 256 index 512 and rank 52 index 53: Φ_m(r) ≡ 0 (mod q0) and q_i ≡ -r^i (mod q0) for all i. Not a sparse single-polynomial generator; sparse-generator theorems do not apply. |
| S02 | Measured, infeasible | Run `basis_decode.decode` (general rational lattice, no dyadic restriction) on the Hooiwagen-best rank 52 input, index 53 seed 5, under the natural, reversed and BKZ-40 coordinate orders, and time each. | Superseded by the measurement below: the digit box is 10^156 at cut 1 in all three orders, so the decoder was not run. Do not retry on prime-conductor ranks unless a stripped basis changes the quotient. |
| S03 | Blocked on P2 | `block_profile` and `ramified_decode.decode_ideal` reject rank 52 (dyadic degree required). Measure widths with them only after the prime-conductor generalization exists. | The generalized profile passes the existing degree-16 and degree-32 regression examples unchanged before it is trusted on rank 52. |
| S04 | Proposed | Reduce the preparation frame in the generalized block order instead of the natural order, keeping the exact HNF carry. | On the rank 52 inputs, the projected-tour minimum under the new frame is at most the old one on every input, and `lift` still accepts every stage. |
| S05 | Proposed | Record the fplll BKZ-40 QR log-diagonal per rank 52–112 input as a stand-in ordering signal, and order sweeps by it. | Compare against directory order on a held-out manifest: same set of qualifying vectors, lower CPU to the first qualifying vector. Replace the signal with the true width once S03 is unblocked. |
| S10 | Measured, retained arm | Conductor-step tail grid: `--tower-step D` preparation-only permutation with step `D` a relative degree `φ(m)/φ(m')`. Semantics fixed 23 Dec 2026: permutation applies only during preparation, search stays natural (the pre-fix code crashed in `lift`). Fixed auto-step reproduction on 220-726-0 is bit-identical to the recorded tower `q`. | Measured 23 Dec (`notes/benchmark-runs/tower-order-ab.md`): 220-726-0 step 2 → 4,651,530,939 (−34.4% vs baseline), step 11 → 5,291,603,458; 220-253-0 step 10 → 5,735,730,543 (−9.4%); 224-339-0 step 2 → 6,540,425,748 (−6.8%, beats auto grid there too). Beats baseline 4/4, beats auto grid 1/3. Retained as a standard try-both arm with `--tower-order` auto; use at ranks where preparation is cheap (≤~238 measured), not as extra arms at vacancy ranks ≥442 without evidence. |
| S11 | Measured | Packet-aligned widths: search widths that are multiples of a relative degree `d`, baseline order. | Measured 23 Dec: 220-726-0 widths 33/44 → 5,713,045,399 (−19.5% vs baseline, worse than tower auto); 220-253-0 widths 30/40 → 6,327,952,247 (= baseline). Secondary arm only. |
| S12 | Measured, adopted arm | Bit-reversed (van der Corput) **window order** (`--window-order bitrev`): dyadic packet order applied to tour windows. Smoke rank 52: −3.1%. 444-669-0 A/B from shared BKZ-20 width-54 terminal (width 66, tours 3, nodes 1e6): bitrev best_phase 1,244,979,945,463 vs ascending 1,356,602,400,998 (−8.2%, similar stage wall). | Adopted as try-both arm (23 Dec). Dyadic 512-1024-1 A/B from shared width-42 terminal running. Packet-shell theorem itself does not transfer (child η≈2^320 vs 2k−1≤63; `notes/DESCENT_SPARSE_SUBLATTICES.md` Addendum 2) — bitrev is its practical ordering residue. Full record: `notes/benchmark-runs/bitrev-ab.md`. |
| S13 | Measured, promising | BKZ preprocessing of a saved terminal frame (`fplll` BKZ on the terminal basis, then `--basis` relaunch). Notes: fplll 5.4.5 CLI input is the bracket format `[[..] [..]]` (no commas, outer brackets); `dd` is not compiled for BKZ and `double` diverged (`infinite loop in babai`) on the 442 frame — use `-f mpfr -p 256`. BKZ caps must sit well inside any `timeout` wrapper or the partial basis is lost. | Chain measured 23 Dec on 442-443-0 via TECHPLAN S14 rounds vac2–vac10: BKZ-20 frame → escalated widths 54→90 from checkpoints → qualifier 181,822,971,283 (submitted/accepted), then tightened vac10 → **158,070,099,152** (submitted/accepted, norm 397580). Completed-tour BKZ-40 on vac9 tour-3 frame (5200 s cap, time-limit flush): shortest frame row 170,912,203,853 vs tour-3 frame 184,993,402,233 — better than its input frame, worse than vac10 best-approx frame row (159,062,230,320); vac11 (that frame, tightened below 158,070,099,152) found **118,186,360,032** (exact phase tour 4; submitted/accepted norm 343782); vac12 continues tightened below it from vac11 best-approx frame. vac12 found **114,115,557,038** (submitted/accepted norm 337810); vac13 tightened below it launched. vac13 found 106,848,876,934 and vac14 found **105,426,373,205** (both submitted/accepted); vac15 tightened below it launched (tour-1 event already 104,086,636,882). SVP saturation batch (24 Dec): 162 bitrev best_phase 70,272,139→76,173,674 (no gain width78), 172: 104,708,213→102,461,634, 160-187 tightened cold best_native 67,341,574 (leader 10,565,533). BKZ-50 stages failed to flush at 442/150 (single enumeration subproblems exceed cap granularity). vac13 found **106,848,876,934** (accepted norm 326877); vac14 tightened below it launched. SVP line opened 24 Dec: cold centered runs at 150-151/160-187/162-163/172-173 gave best_phase 52.9M/134M(native 74.0M)/82.1M/108.3M vs SVP cutoffs ~10.5-12.0M (5-9x in q); progressive BKZ (30 capped 45.1M row, 40 capped 38.6M row) + bitrev search on 150 reached 35,678,073 (3.4x above SVP cutoff). Completed-tour BKZ-40→50 progressive test on vac11 frame FAILED at BK40 stage (3900s wall, no flush — single enumeration subproblem exceeding internal cap granularity); BKZ50-on-150 running. Completed-tour BKZ-40→50 progressive test on vac11 best-approx frame running (see LARGE_RANK_THEORY reconciliation). BKZ-30 frame was worse than tour checkpoints and not adopted. Rank-52 precedent negative; adoption at rank ≥220 only. |
| S14 | Running | Vacancy protocol for ranks ≥442 (PLAN L2.7): cold run to width-30 terminal basis, relaunch with `--basis` and 3600 s. | A run counts only with a `Basis.verify`-passing qualifier `q ≤ organizer_approx_q_max` in `result.json`; ingest and submit it as a vacancy fill. Measured costs: 442-443-0 preparation 177 stages / 758 s under load, width-30 stage 256 s; first 1200 s attempt ended `wall limit during search` (width 42), best verified 648,071,850,629,928 vs cutoff 204,790,902,469 — schedule incomplete, not a quality bound. Relaunched runs (23 Dec) completed the full schedule with best verified 7,112,801,740,969 (442-443-0, 34.7× above cutoff) and 8,477,010,288,347 (448-449-0, 40.3× above): still no vacancy fill. Next lever is frame quality (S13), not schedule length. Escalated vac3 (widths 54/66, tours 5, nodes 2·10^6 from the vac2 width-54 terminal, no BKZ) reached best_phase 1,504,144,095,625 (7.3× above cutoff) before its 3600 s wall limit in width 66 — better than the BKZ-frame test's 2,139,766,089,779 at tours 2. vac4 combines both (BKZ-20 frame, widths 66/78/90, tours 5, nodes 2·10^6); BKZ-30 on the BKZ-test terminal frame running in parallel. No qualifier at or below cutoff yet on either arm. |

### S01–S03 baseline (21 December 2026)

Before S01, the published path was measured on rank 52 only. A batch over 126 rank-52 inputs with `--gmp-rows --wide-search`, widths 30/42/54, five tours and 2,000,000 nodes per window reached **3,154,590** on index 53 seed 5. The leader's q on that rank is **2,981,515** on index 53 seed 246, an input the repository does not hold. Single-input runs on seed 3 with every combination of widths 20–52, 1–20 tours, up to 10,000,000 nodes, centered and physical metric, ascending and spread window order, shared search and live prime phase all returned 3,268,970 on that input. A BKZ-20 and a BKZ-40 basis from fplll 5.x (`fplll-tools`, installed on the remote host) passed through `--basis` returned 3,154,590 on seed 5. The frame, not the tour budget, is the limit.

### Measurements and limits

Rank-52 projected-tour runs take 4–11 CPU seconds per input at the settings above.

### S02 measurement (21 December 2026) — general decoder is infeasible on rank 52 in every order tried

`basis_decode.decode` does not restrict the degree, but its cost is O(n W) with W the largest number of extendable prefix syndromes at a cut. `cut_states` enumerates a digit box whose size is the product of the diagonal entries of the quotient HNF at that cut, so that product bounds the work before any decoding starts. On index 53 seed 5 (HNF SHA `70dc3480…`), the largest box is **10^156.36 at cut 1** under the natural order, the reversed order, and an order sorted by the column norms of a BKZ-40 basis. The value equals log10 of the modulus, which is about 2^520: the lattice has one direction of index q and no coordinate permutation changes that. The decoder was therefore not run. A reduced basis does not help because the width is a property of the quotient, not of the basis.

This is the reason the manuscript's block-profile theorem removes the ramified exponent first: the width becomes small only after the ideal is stripped and ordered by the subfield tower. For a prime conductor that stripping step has no dyadic analogue, so P2 in `PLAN.md` is the item that decides whether exact decoding is possible on these ranks.

### fplll exact enumeration on seed 5

`fplll -a svp` on the raw HNF basis exceeded its 600-second limit without output. It was not retried with a BKZ-reduced input. This is not a result about the minimum.

### Tower/order variants and vacancy preparation (22 December 2026)

Baselines recorded before any S10–S14 adoption:

- **Tail-grid tower order** (current `--tower-order`, step = smallest factor of `n−1`): A/B on six inputs in `notes/benchmark-runs/tower-order-ab.md` — wins −15.2% (220-253-0) and −48.3% (220-726-0), losses +10.2%/+15.9%/+18.2% (220-484-0, 222-223-0, 222-446-0), tie (224-339-0). Retained rule: try both orders, keep smaller verified `q`. The grid step has no conductor meaning (3×73 on 219 tail coordinates for the −48% case); S10 tests conductor steps.
- **Centered+live, tightened caps** (`notes/benchmark-runs/centered-live-tightened-2026-12-22.md`): at the behind-leader schedule, centered best_phase vs physical incumbent — 928,765,512 vs 787,056,885 (226-454-0), 636,335,515 vs 702,713,995 (222-446-0), 979,772,128 vs 797,109,741 (228-458-0), 1,287,188,984 vs 1,006,021,240 (238-478-0). No qualifier under any tightened cap. Centered stays a try-both arm.
- **Offline rotation squeeze:** min over the full `ζ`-orbit of each of the 21 behind-leader qualifier words is at `t=0` on all 21 (0.00% gain, `notes/benchmark-runs/rotation-squeeze-2026-12-22.tsv`). No free improvement remains in post-processing incumbents.
- **Vacancy preparation costs (S14):** 442-443-0 (physical) — preparation 177 stages, 757.6 s wall under remote load; width-30 stage 255.2 s CPU (18 events); width-42 stage hit the 1200 s budget wall. 448-449-0 (centered+live) — 180 stages, 774.0 s; width-30 261.6 s (12 events). Best verified words from the incomplete schedules (648,071,850,629,928 and 1,067,303,912,934,394) sit ~3000× above the Approx cutoffs (204,790,902,469 and 210,287,901,037) and measure only that the schedule was unfinished. Both relaunched from their width-30 terminal bases with `--basis`, 3600 s.

Root/hull closure measurements behind S10–S12's premise (tower structure exists in coordinates but not in the quotient) are in `notes/benchmark-runs/root-hull-check-2026-12-22.tsv`: geometric HNF and `r ≥ 2^1498` on all 47 held inputs, hull 0 except dyadic 512.

 Round 22 (25 Dec): 442 q=73,817,693,217 (271694), 378 q=23,244,198,764 (152460) — submitted/accepted; vac30/beat23 continuations launched. Persistent 30-min saturation loop renewed (aut_2ade222d700135dFiE7Ho6wF0n, 48h). Record campaign (25 Dec 2026): Approx records beaten — 352-353-0 q=63,942,008,814 (252868, was 90,684,277,481), 346-347-0 q=106,651,967,475 (326576, was 111,972,043,682), 228-458-0 q=596,151,567 (24416, was 598,674,448); all submitted/accepted. SVP tie batch attempted 25 Dec: 105/105 rejected by organizer ("Norm to beat in dimension N is <rank leader>") — SVP gate is the rank leader across seeds, not the cutoff; exact-length ties stay unsubmitted. Campaign launched against Smith (560-1124, 520-521, 500-1004, 512-1024-1), molamaker (490-491), Brayon (498-499) and SVP rank-leader seed sweeps (52/58/64/70/72/82/84). q=3329: tower finds prime-ideal minima (norm^2 4/6/10 at ranks 32/64/128) instantly; general Construction-A (index 3329^{k/2}) is outside the runner wire format (det=p forced); off-runner planted error recovered by LLL at k=64/128, k=256/512 hit fpylll Babai infinite-loop (float GSO precision) — relaunched with MPFR-192 GSO.

 Dominance win 25 Dec: 310-622 q=27,215,786,936 (164972) beats Brayon 33,445,460,161 — submitted/accepted; dom310b continuation tightened below it. 310 round3 q=18,300,516,781 (135279) and 306-614 q=30,391,053,139 (174330) beats Brayon 39,357,401,768 — submitted/accepted 25 Dec; dom310d/dom306e continuations launched. 310 round5 q=10,843,535,182 (104132), 306 round3 q=10,225,075,405 (101119) — submitted/accepted 26 Dec; dom310g/dom306h continuations launched. SVP note: server gate is integer norm < leader norm, so SVP caps are (leader_norm-1)^2; 52/58 seed-sweep hits reproduced Brayon vectors exactly (not submittable), 72 distinct but norm-tied - all relaunched at (L-1)^2 caps. Dominance queue (25 Dec 2026, hand-collected target list adopted): 73 Approx dimensions to take from their leaders (cap = leader_norm^2-1), several arms each (physical/centered where conductor prime or twice-prime, bitrev). Wave 1 launched: 280-281 (cap 3028521023), 92-282 (6749603), 252-301 (1043225400), 288-1080 (11846798648), 306-614 (39357401768), 260-393 (1250117448), 292-586 (13852113024), 96-312 (7027800), 268-269 (1358512163), 238-478 (648771840), 296-596 (6413126723), 486-487 (127651856655). Wave 2 queue by gap: 310-622, 104-318, 220-484, 262-263, 102-103, 272-289, 316-634, 282-566, 138-139, 112-113, 116-354, 330-331, 108-109, then cold giants 660-661/656-1245/652-653/606-607/600-601/552-1108 and mid dims 456/452/440/432/424/416/400/392/388/372/360/192/166. Full table scan 25 Dec: 198 Approx dimensions, Hooiwagen leads 74, trails 72, missing 48. Point 3: BKZ-40 stage failed at k=256 random-code CA (timeout flush) - BKZ-30 long-cap relaunched; Python module prototype too slow (n=128 timeout) - C++ GMP port queued on exact_lll core.

S15 Theory/codebase parallel track (26 Dec 2026): TOWER_RECOVERY.md sections 9-12 record the k=128 plant recovery (BKZ-20 tour 1, verified), the k=256 stock-BKZ Babai segfaults at every float type, the tower row-permutation negative result (GS tail collapse), alpha packet budgets in ca_enum_custom (k=64 validated; k=128 enumeration still >10^8 nodes), exact_lll --towerrows diversity, and the ca_tours exact projected-tour BKZ replacement spec. auto_hunt.py (stock-free-hall) automates the production ladder locally; MANUAL 8.8 maps Hooiwagen-native steps vs external BKZ. Approx gate corrected: integer norm vs rank-wide leader in both halls, caps are (leader_norm-1)^2.

### Watchlist: Construction-A small-modulus instances (added 24 Dec 2026)

From the code-lattices examples: lattices with `qZ^k ⊆ Λ ⊆ Z^k`, index a
power of the modulus. Ordered by difficulty (start with the first):

1. `q=3329` (13·2^8+1) — smallest modulus; code-lattice cube/hull methods
   are feasible here. Not in the current held inputs (no idx=3329 rows).
2. `q=12289` (3·2^12+1) at `d∈{512,1024}` — dyadic-adjacent dimensions;
   watch only until the 512 dyadic chain produces a qualifier.
3. `q=8380417` (2^23−2^13+1) — huge index `q^k`; last resort.

None are in `entries.sqlite3` as inputs (checked 24 Dec). Revisit after
the 442/444/512 chains in S13/S14 produce their next qualifiers; the
3329 instance is the entry point if pursued (small p makes hull
enumeration and Construction-A readout practical, unlike q0-scale moduli).

## Next decision

Measure how frequently administrative requests arrive in groups before introducing a persistent worker. For T05 and T06, measure where a refresh spends CPU. Any incremental implementation needs comparison with a full rebuild after additions, revisions and removals, rollback tests for failed writes and explicit cache invalidation tests when dependencies or validation rules change.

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

## Winning strategies distilled from past wins (26 December 2026)

Distilled from the measured record above, MANUAL §8.4–§8.8/§10.4, the
submission queue history, and the certified-minima archive. Each item cites
the win or measurement that earned it; anti-patterns are measured losses.

### What produced accepted records

1. **Tightened-cap chaining from the best frame.** Relaunch each round from
   the best terminal/tour/best-outside frame with cap set to the rank-wide
   leader's `(norm-1)^2`, escalating width/tours one 3600 s round at a time.
   Measured chain (442-443-0, §8.6): 7.11e12 → 2.14e12 → 1.50e12 → 9.20e11 →
   5.37e11 → 3.64e11 → 2.77e11 → 2.07e11 → **181,822,971,283 qualifier**, then
   eight further recorded improvements to 73,817,693,217. The 310 and 306
   chains stepped down the same way (27.2e9 → 22.1e9 → 18.3e9 → 11.7e9 →
   10.8e9; Brayon's 39.4e9 beaten to 30.4e9 → 15.7e9 → 10.2e9).
2. **Vacancy filling.** Where no leader exists, any verified qualifier below
   the organizer cutoff takes the rank (442 filled 23 Dec 2026, accepted at
   norm 271694; earlier SVP vacancy fills in the queue history).
3. **Same-lattice tightened beats.** Cold tightened searches with
   cap = posted q − 1 beat Brayon's posted vectors on their own lattices
   (348: 47,592,810,900 < 94,071,391,935; 344, 342, 366 likewise, 24 Dec).
   Gate is rank-wide integer norm, so always re-derive the cap from a fresh
   hall parse — a same-lattice cap is not the rank cap (316-634: our verified
   167,829 beat Brayon's 176,012 on that lattice, but rank 316's leader is
   Smith's 35,026 at index 317; submission correctly rejected).
4. **Prep diversity arms, try-both and keep the verified minimum.**
   Tower-order prep wins −15.2% and −48.3% on 2 of 6 measured inputs and
   loses +10–18% on three (§8.5); centered+live-phase won 1 of 4 (§8.4).
   Dyadic bitrev window order is the campaign default. Diversity changes the
   prep path and the local minimum reached; it is not a decoder.
5. **Projected tours with exact phase readout.** The bench's projected tours
   plus exact phase grades and signed physical readout produced the recent
   qualifiers (e.g. seed316benchU4 exact-phase q=28,166,553,525). Every
   returned word is `Basis.verify`-checked against the literal organizer
   HNF — no exceptions (§8.8).
6. **External BKZ frame surgery, adopted only on a completed win.** A stock
   BKZ frame between Hooiwagen searches helped at vacancy ranks (§8.6), but
   only completed tours whose frame beats its input count. Stock fplll BKZ
   does not complete at rank ≥256 on this host (Babai faults/timeout flush),
   so the bench's own projected tours are the reliable engine there; the
   C BKZ-block engine (`bkz_fast`) is the replacement path.
7. **Seeded warm starts from posted leader vectors.** FLINT exact
   unimodular completion (20–45 s, verified `U@Uinv=I`, row 0 = posted
   vector) replaces the CRT pipeline that burned 8 h without finishing.
   Seeded benches reproduce the seed as baseline best_native; tours must
   beat the seed q to matter.
8. **Exact enumeration for certification and small-rank finds.**
   `enum_fast` (MPFR Gram–Schmidt, long-double DFS, GMP exact leaves)
   exhaustively proved no sub-cap vector exists on lattices 52-53-246,
   54-81-65, 56-87-21 and 60-93-1 (found=0 at cap radius), matching the
   certified-minima archive's closed-ball/signed-shell proofs. Certification
   tells us where to stop spending; at small ranks the same enumeration
   finds sub-cap vectors where they exist.
9. **Pruned enumeration with count-proportional budgets** recovered the
   q=3329 plants at k=64/128. Budgets must be `(assigned fraction)^alpha`
   shaped; GS-mass-proportional budgets starve tail levels and cut the plant
   (measured negative result).
10. **Saturation with immediate refill.** Chains compound only if frames
    keep cycling: refill finished slots at once, keep the remote saturated,
    and cap bench threads (OMP/BLAS=1) plus boost enum session scopes
    (`cpu.weight`) — session-scope fairness otherwise flattens all
    priorities to ~2% CPU each (measured 26 Dec 2026).

### Anti-patterns (measured losses, do not repeat)

- Width escalation alone on a plateaued frame: `best_phase` returns the
  input frame's own value unchanged round after round.
- Centered metric on prime/twice-prime-ineligible conductors (crashes);
  tower-order combined with `--resume-precision` or `--basis` (no effect).
- Same-lattice caps mistaken for rank caps; submitting ties (105 rejected
  25 Dec — the server compares integer norm rank-wide).
- CRT prime budgets sized by guesswork (500/900 primes, 8 h, no finish)
  where an exact FLINT inverse takes 20 s.
- Duplicate launches of the same round: herd thread load (~170 on 28
  cores) starved every worker to single-digit CPU percentages.

## Attack plan vs Smith (27 Dec 2026; exclusive 120 vCPU host)

Compute baseline: Smith's 560 entry is BKZ-101, 514.7 h on a dual Xeon
Gold 6430 platform (~56 cores, ~29k core-hours for one tour). Our
exclusive 120 vCPU is ~2.1x his core count forever, not per tour.
Conclusion: do not race beta-101 at 560 head-on. Win by (a) complete
enumeration where it is exact (n <= ~110), (b) seeded long BKZ tours
interlaced with Hooiwagen benches at mid ranks over weeks, and
(c) taking every vacant/weak rank, where retaking costs Smith a
500 h-class tour he will not spend everywhere.

### Tier 1 — beatable now (fleet already executing)

- SVP 78-110 crack lattices (68 ZIP lattices): exhaustive `enum_fast4`
  at rank caps + `bkz_fast7` tours + escalated benches. Weak/non-Smith
  leaders: Zhao 92/100, Deneuville 84/96, Ishiguro 80, Li/Kuo 104,
  Hashimoto/Wang 108/110, Brayon 78/82/88/102/106. Any find with integer
  norm <= rank leader - 1 is a record (submit; then retighten that
  rank's caps to the new leader).
- SVP 52-72 certifications: 52/54/56/60 already proved closed
  (found=0 at cap); 58/64/66/70/72 hunts running. A find beats the
  rank; closure frees cores for Tier 2.
- Approx closest norm gaps (ours vs Smith): 378 (152460 vs 89683,
  1.70x), 442 (271694 vs 137239, 1.98x), 228 (24416 vs 11137, 2.19x).
  Seeded BKZ tours + tightened-cap chaining here first among Approx.

### Tier 2 — seeded long war, Smith mid ranks (306/310/316/346/352)

FLINT-seeded bases (row 0 = his posted vector) -> `bkz_fast7` beta-60
tours (306/310 running; v7 full-space insertion accepts, det-checked)
-> escalate beta-80 -> Hooiwagen bench interlace (extract -> seed ->
shrink -> bench). Measured plateau risk: seeded benches alone return
the seed vector unchanged, so frame quality must come from the tours,
not width escalation. Gate: tour output Bmin < seed q (e.g. 306:
< 946,656,720), then bench/enum for a sub-seed vector.

### Tier 3 — vacancies and huge ranks (>=442, incl. 560)

Vacancy protocol (S14/vac4): BKZ-20/30 frame, widths 66/78/90, tours 5,
tightened caps. Exclusive cores now afford the 442-class preparation
(758 s measured under shared load) without starving Tier 1. Each
vacancy filled is a rank Smith must spend a 500 h-class tour to retake.
560 stays a background lottery (his 498361 is 85x GH; a beta-80 seeded
tour runs only in leftover weight).

### Tier 4 — q=3329 (background)

exact512 + ca hunts at low weight; plant recovery at 256 is a lottery
ticket, not plan-critical.

### Operating rules and decision gates

- Weights: enum hunts 10000 (find/certify) > bkz tours 500-1000 >
  benches 200 (OMP/BLAS=1). Refill finished slots instantly (15-min
  automation loop); saturate 120 cores, never herd.
- Submit only `Basis.verify`-passing vectors with integer norm <= the
  fresh rank-wide leader - 1 (re-parse the hall live; never ties,
  never reproductions of posted vectors).
- Milestones: first crack find at 78-110 -> submit + retighten rank;
  cert 58-72 closure -> cores to Tier 2; bkz306 beta-60 Bmin < seed q
  -> seeded bench wave; 442 vac4 frame below cutoff/7.3 -> escalate.
- Bigger compute only if Tier-2 beta-80 tours prove necessary and too
  slow: same-provider larger instance (Lambda 120 -> 256+) is the
  burst option. Decision gate is the beta-60 result, not now.

## Generator / low-rank probe (27 Dec 2026): sub-52 ranks unsubmittable

All 35 local candidates for the vacant ranks 4-48 (16 SVP + 19 Approx,
`Basis.verify`-checked vs DB HNFs, `/tmp/cheap_candidates.json`) were
probed live. Result: server silently rejects every sub-52 submission
pre-check (form re-rendered with error-styled Vector label, no Checking
section), under both `dimension=idx` and `dimension=rank` semantics.
Rank 52 (idx53) processes normally. The submission catalog therefore
starts at rank 52; the 4-48 vacancies are permanent from the form's
point of view. Controls confirm the pipeline: previously accepted
vectors (idx521, idx186, idx53) get Checking + norm verdicts, and a
junk vector (e1) gets "not in the lattice" — membership is genuinely
checked against the server's lattice.

Generator route also closed as-is: `find_determinant` uses NTL's
seeded PRNG (`SetSeed` + `RandomLen_ZZ` + `ProbPrime` stepping), whose
stream differs between the organizer's original NTL build (the ZIP
fixtures / server lattice) and current Ubuntu libntl. A short vector
from our locally generated (186,0) lattice (q=7,672,319) was rejected
as "not in the lattice with seed 0 and index 186", while the DB/ZIP
vector for the same fixture passes. Minting server-identical fixtures
for arbitrary seeds would require reimplementing the organizer-era
NTL PRNG stream exactly (validatable against the 2,337 ZIP dets in
`inputs/`); even then, sub-52 ranks would remain catalog-blocked.
Seed-lottery at ranks >=52 via reproduced PRNG is a possible future
lever, not a cheap win. (Superseded same day: PRNG reproduced in
`organizer-generator/`; minted-seed submissions pass server membership
at rank >= 52 — the lottery is open. See PIPELINE.md §5.)

## Progressive BKZ inside Hooiwagen (design, 27 Dec 2026)

Question: implement progressive BKZ (escalating block sizes with
insertion) natively in Hooiwagen instead of external fplll frames
(`progressive_bkz.py` fails at k>=256: Babai segfaults). Key observation:
`benchmark.py:search()` already is a progressive schedule — widths
ascend, the worker returns a terminal frame, `verified_frame()` gates
it, and the frame carries into the next width. What is missing is
(a) insertion of enumerated block winners into the frame between/within
tours and (b) a delta ramp (settings hardcode 995/1000).

Design (worker-side, `observed_tours_wide_rows.cpp`):

1. **Insertion at tour boundaries.** Port `bkz_fast7`'s det-safe rule:
   block winner combo -> coordinates in the FULL frame Gram-Schmidt
   basis (support-sized, not block-truncated — the truncated-coordinate
   bug broke determinants until full suffix coords + modular det
   rollback fixed it). Drop the now-dependent row; accept only if the
   GS profile (sum log bnorm) strictly decreases. Python's
   `verified_frame` remains the backstop gate per stage.
2. **Delta ramp.** `--delta-ramp 990,995,999` indexed by width stage,
   replacing the constant 995 in stage settings. Cheap blocks first
   (string reduction at low delta), quality later — the progressive-BKZ
   economy, without fplll.
3. **Tower reconciliation: none needed, by construction.** Tower-order
   is a preparation-only column permutation, cleared before search
   (`set_col_perm(None)`); search and insertion live in natural
   coordinates. Restriction stays: tower-order is a no-op with
   `--basis`/resume-precision, so progressive runs after tower prep
   must start cold or from a tower-produced terminal frame.
4. **Centered/live-phase reconciliation: phase guard.** In centered
   metric the frame carries phase-0 representatives; an inserted combo
   whose phase is nonzero would leave the represented coset and fail
   `verified_frame`. Guard: compute candidate phase with the existing
   live-layout parameters (`live_prime_cycle`/`live_phase_stride`,
   `read_phases` machinery) and insert only phase-0 combos when
   `native_metric` is centered. Physical runs are unaffected.
5. **Support reconciliation: clip windows, keep tail untouched.**
   Widths already clip to `min(w, support)`; insertion drop-row must
   stay inside the support window and GS coordinates span the support
   frame only. Outside-support identity tail is never touched, so
   full-frame `verified_frame` composition is preserved.

Rollout: Phase 0 (immediate) — call `bkz_fast7` as an external frame
stage in the `auto_hunt.py` ladder (det-checked C tool, no fplll
Babai exposure). Phase 1 — worker insertion + delta ramp behind
`--bkz-insert` / `--delta-ramp` flags, validated by (i) scrambled-basis
det-preservation test, (ii) A/B cold bench vs bench+insert at equal
budget on a rank-78 crack lattice (best q + terminal GS profile),
(iii) seeded 306/310 frames vs their q gates. Until Phase 1 lands,
`bkz_fast7` tours + bench interlace (extract -> seed -> shrink ->
bench) remains the production path.

Status 27 Dec 2026 (implemented + A/B on demo150-prog, local M5):
worker insertion pre-existed (`observed_tours_wide_rows.cpp:insert`,
unimodular +-1 pivot); added `--delta-ramp` (per-stage delta numerators;
990/995/999 verified in stage params locally and remotely).
Optimizations measured: (i) exact hash-skip of window re-enumeration
(bit-identical projected Gram => identical winner) — stage CPU −23%,
trajectory-identical logic, best improves only via saved time;
(ii) global incumbent radius sharing — floor must stay ≥0.9× (a 0.05
floor strangles all later windows: best 181M vs 53M, measured and
reverted to 0.9); (iii) `F=double` + `-march=native -ffast-math` —
CPU-neutral locally (FP was not the bottleneck; strided delta access
and redundant enumeration are); (iv) OpenMP frozen-frame parallel
batch (env `BENCH_PARALLEL=1`, snapshot-accept insertions) — executes
8× CPU in 142s wall but final best 56.0M vs serial 48.1M at equal
300s budget: stale-batch insertions degrade trajectory despite
snapshot acceptance; NOT production. Rotation folding dropped:
rotated winners are not supported on single windows of a reduced
frame (combo support leaves the window), so no free insertions exist
outside a rotation-closed basis. Production path: serial worker +
hash-skip + incumbent(0.9) + delta ramp; parallel only via more
lattice-level units. Tightening doctrine (uncapped start, cap =
best−1 per round, warm-start from terminal frames — cold restarts
lose progress, measured r3cent 64.1M vs warm r2 47.7M) is now the
default launch pattern (bench5/6/7, auto_hunt waves, demo150/110).

### 2026-12-29 hourly update — strategy verdicts from production

- **SA3 (polished-potential Metropolis, ils_sa3.py committed 5a96e8af5): NEGATIVE on dim80 testbed.**
  200 steps, energy varied per step, but harvests 0/4 improved (late harvests worse as walk
  degraded frame). Frame-potential walking does not change combo outcomes.
- **SA4 basin-hopping (cheap hops, T in q-units): NEGATIVE on dim80.** 30/30 hops returned the
  incumbent combo exactly; search is the attractor, frame perturbation is re-reduced away.
- **Hybrid ILS+SA-walk perturbation: flat** across elitists (cycles 0-7, harvests reproduce elitist).
- **Elitist ILS on seeded frames remains the micro-gap tool:** round-0 sub-leader hits at 180
  (q=12,503,432; crossing needs <=12,496,225) and 250 (q=426,820,582; crossing <=426,794,881),
  then flat. Mass replicas (8 seeds x 7 targets) + wide variants (92/110) running.
- **Rank220 crossed via seq-frame elitist ILS round 11** (q 336.7M -> 256,996,698, norm 16031<17748):
  healthy drop, not a micro-gap. Recipe: uncapped seq -> tighten -> elitist ILS from s2 frame.
- **Prep at rank>=440:** 25-bit-step cold lifting guard-dies (~bits 4250). Env-gated big steps
  (BENCH_PREP_STEP/_MAX, committed fe8376f0c) pass the guard at 444/448 but worker trials reach
  ~50min each; FLINT-LLL frames as --basis (prep-skip) is the reliable route (460 lllframe done,
  444/448 LLL frames built). 444/448/460 ILS descents improving per round.
- **Enum certification:** dim80x220 at 140B/200B nodes, no sub-cap find (inconclusive until budget end).

### 2026-12-29 hourly update #2 — SA4/BKZ/prog verdicts

- **SA4 basin-hopping (cheap hops, T in q-units to gap scale): NEGATIVE on dim80 testbed.**
  30/30 hops returned incumbent q=4,964,701 exactly; frame perturbation is re-reduced away by
  search prep. Frame-space SA of any flavor (SA2/SA3/SA4/hybrid) does not move combo outcomes
  on these lattices. Do not roll SA onto elitists.
- **BKZ-7 tours on seeded frames:** sweep 0 completes with b0 = leader q (180: 75 ins/65 rej,
  b0=12,575,590; 250 attempts ongoing). Insertions accepted but no sub-leader row produced yet.
- **Progressive-BKZ prog rounds on elitist frames:** 160 reproduced leader q exactly (no improvement);
  180 died deterministically at prep guard on the elitist frame (identical failure replay on lighter
  relaunch). Prog route for 180 closed via that frame; seeded ILS/Wx/enum/BKZ remain.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) 3.86B nodes no find; enum250
  (cap 426,794,880) just launched. enum220 (dim80x220) at 141.9B/200B nodes, no find.
- **Big-step prep (BENCH_PREP_STEP env):** passes the old ~4,250-bit guard death zone at 444/448
  (status 0 at bits 4361/4480), but worker trials reach ~50 min at bits ~4,660 — frame_text
  serialization + GS dominates. FLINT-LLL frames as --basis remain the reliable >=440 route.
- **Micro-gap elitists:** seeded round-0 gains stand (180 Δ7,207q; 250 Δ25,701q; 160 Δ6,142q);
  mass replicas (8 seeds x 7 targets), Wx variants, micro-kick variants, hybrids all flat through
  sampled rounds. 444/448/460 ILS descents improving steadily (288.8B / 328.8B / 405.7B q).

### 2026-12-29 hourly update #3 — BKZ/enum/prog verdicts

- **BKZ-7 tours on seeded frames:** sweep 0 completes at b0 = leader q (180: 75 ins/65 rej;
  output min row still leader). Later sweeps inserting occasionally; no sub-leader row yet.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) and enum250 (cap 426,794,880)
  running, no finds in first ~4B/134M nodes. enum220 (dim80x220) at 142B/200B nodes, no find.
- **Prog rounds on elitist frames:** prog180 guard-dies deterministically on elitist-frame prep
  (identical failure replay on lighter relaunch); prog160 reproduced leader q exactly;
  prog250-centered prep worker stuck >35 min with 0-byte log (killed). Prog route is not the
  micro-gap closer; seeded elitist ILS + enum + BKZ remain the attacks.
- **Mass seeded replicas (8 seeds x 7 targets) + Wx variants + hybrid:** flat through sampled
  rounds; only round-0 micro-gains from the original single seeded units stand
  (180: 12,503,432 Δ7,207q; 250: 426,820,582 Δ25,701q; 160 Δ6,142q; 210 Δ16,242q).
- **444/448/460 ILS descents:** improving nearly every round (444: 288.8B q; 448: 328.8B q;
  460: 405.7B q) but still orders of magnitude from the Hermite bound (server rejects
  pre-check). LLL-frame prep-skip is the working route at >=440.

### 2026-12-29 hourly update #4 — BKZ/enum/prog verdicts

- **BKZ-7 tours on seeded frames:** sweep 0 completes at b0 = leader q (180: 75 ins/65 rej;
  250: 98 ins/217 rej over sweeps 0-1); insertions accepted but no sub-leader row produced.
  Tours continue into later sweeps.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) at 4.1B nodes no find;
  enum250 (cap 426,794,880) at 218M nodes no find. dim80x220 certification at 142B/200B nodes,
  still inconclusive (budget-stop != certificate).
- **Prog rounds on elitist frames:** prog180 guard-dies deterministically on elitist-frame prep
  (identical failure replay under lighter relaunch) — route closed for that frame; prog160
  reproduced leader q exactly; prog250-centered prep worker stuck >35 min (killed, 0-byte log).
- **Mass seeded replicas / Wx / hybrid / micro-kick:** flat through sampled rounds; only
  round-0 micro-gains from the original single seeded units stand (180 Δ7,207q; 250 Δ25,701q;
  160 Δ6,142q; 210 Δ16,242q; 200 Δ18,326q; 162 Δ13,952q).
- **444/448/460 ILS descents:** improving most rounds (444: 288.8B q; 448: 328.8B q;
  460: 405.7B q) but still ~10x in norm from the server Hermite bound (pre-check rejects).

### 2026-12-29 hourly update #5 — prog/BKZ/enum verdicts

- **Prog rounds on elitist frames:** prog180 (both attempts) dies deterministically — stage
  timeout with empty outcome on elitist-frame prep; prog160 reproduced leader q exactly.
  Prog route on already-elitist frames is not the micro-gap closer.
- **BKZ-7 tours on seeded frames:** 180 sweep 0 at leader q (75 ins/65 rej), sweep-1 attempts
  running, output min row still leader q. 250: sweeps 0-2 all at leader q (98+111 ins/sweep).
  No sub-leader row produced by BKZ yet.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) 7.9B nodes no find;
  enum250 (cap 426,794,880) 3.1B nodes no find; dim80x220 at 146B/200B nodes, no find
  (budget-stop will be inconclusive, not a certificate).
- **Mass seeded replicas + Wx + hybrid + micro-kick:** flat through sampled rounds; only
  original single-unit round-0 micro-gains stand (180 Δ7,207q; 250 Δ25,701q; 160 Δ6,142q).
- **444/448/460 ILS descents:** still improving most rounds (444: 286.3B q; 448: 328.6B q;
  460: 405.7B q) — steady descent, still orders of magnitude from the Hermite bound.

### 2026-12-29 hourly update #6 — BKZ/enum verdicts

- **BKZ-7 tours on seeded frames (complete):** 250 finished 3 sweeps at b0 = leader q
  (426,825,958); no sub-leader row produced. 180 sweep 0 at leader q, sweep-1 attempts running.
  BKZ insertion alone does not cross micro-gaps on these frames.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) 11.4B nodes no find;
  enum250 (cap 426,794,880) 5.6B nodes no find; dim80x220 certification 150B/200B nodes,
  no find (inconclusive until budget exhaustion).
- **Prog rounds:** prog180 guard-dies deterministically on elitist-frame prep (closed route);
  prog160 reproduced leader q exactly; prog250-centered prep worker wedged >35 min (killed).
  Progressive-BKZ tightening from elitist frames is not the micro-gap closer either.
- **Mass seeded replicas / Wx / micro-kick / hybrid:** flat through sampled rounds across
  70+ units; only original single-unit round-0 micro-gains stand (180 Δ7,207q; 250 Δ25,701q;
  160 Δ6,142q). Search appears to have a hard floor at the incumbent combo per lattice.
- **444/448/460 ILS descents:** still improving most rounds (444: 286.3B q; 448: 328.6B q;
  460: 390.8B q) — steady descent, still far from the server Hermite bound (pre-check rejects).

### 2026-12-29 hourly update #7 — BKZ/enum completion verdicts

- **BKZ-7 tours on seeded frames (complete):** 250 finished 3 sweeps at b0 = leader q
  (426,825,958); 180 sweeps 0-1 at leader q. No sub-leader row produced by BKZ on either frame.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) at 17.6B nodes no find;
  enum250 (cap 426,794,880) at 9.8B nodes no find; dim80x220 certification at 156.9B/200B
  nodes, still no find (inconclusive until budget exhaustion).
- **Prog250-centered:** prep worker wedged >35 min with 0-byte log (killed). Centered prep on
  elitist frames is pathological like prog180's guard-death; prog route closed on elitists.
- **Mass seeded replicas / Wx / micro-kick / hybrid:** still flat through sampled rounds;
  only original round-0 micro-gains stand (180 Δ7,207q; 250 Δ25,701q; 160 Δ6,142q).
  Combined with SA3/SA4/hybrid negatives, frame-space exploration of any flavor reproduces
  the incumbent combo — the search attractor, not the frame, is the binding constraint.
- **444/448/460 ILS descents:** improving most rounds (444: 268.4B q; 448: 303.8B q;
  460: 386.1B q) — steady, still far from the server Hermite bound (pre-check rejects).

### 2026-12-29 hourly update #8 — BKZ completion verdicts

- **BKZ-7 tours on seeded frames (complete):** 180 finished 3 sweeps at b0 = leader q
  (12,575,592); 250 finished 3 sweeps at leader q (426,825,958). Insertions accepted
  throughout but no sub-leader row produced on either frame. BKZ alone does not cross
  micro-gaps on seeded frames.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) at 23.1B nodes no find;
  enum250 (cap 426,794,880) at 13.9B nodes no find; dim80x220 certification at 163B/200B
  nodes, still no find (inconclusive until budget exhaustion).
- **444/448/460 ILS descents:** still improving most rounds (444: 225.7B q; 448: 272.1B q;
  460: 386.1B q elitist) — steady descent, still far from the server Hermite bound.
- **Micro-gap elitists:** unchanged (180 Δ7,207q; 250 Δ25,701q; 160 Δ6,142q; 210 Δ16,242q;
  200 Δ18,326q; 162 Δ13,952q) across elitist ILS replicas, Wx variants, micro-kick, hybrid,
  SA3/SA4, prog, BKZ, and enum tracks. The incumbent combo per lattice acts as a hard floor
  for bench-search-based methods at current budgets.

### 2026-12-29 hourly update #9 — BKZ180 completion, enum progress

- **BKZ-7 tours on seeded frames (both complete):** 180 finished 3 sweeps at b0 = leader q
  (12,575,592); 250 finished 3 sweeps at leader q (426,825,958). No sub-leader row produced
  by BKZ on either frame. BKZ insertion alone does not cross micro-gaps.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) at 28.1B nodes no find;
  enum250 (cap 426,794,880) at 17.3B nodes no find; dim80x220 certification at 168.5B/200B
  nodes, still no find (inconclusive until budget exhaustion).
- **Mass seeded replicas / Wx / micro-kick / hybrid:** still flat through sampled rounds;
  only original round-0 micro-gains stand (180 Δ7,207q; 250 Δ25,701q; 160 Δ6,142q).
- **444/448/460 ILS descents:** still improving most rounds (444: 225.7B q; 448: 272.1B q;
  460: 377.8B q) — far from the server Hermite bound (pre-check rejects).

### 2026-12-29 hourly update #10 — BKZ completion, enum progress

- **BKZ-7 tours on seeded frames (both complete):** 180 finished 3 sweeps at b0 = leader q
  (12,575,592); 250 finished 3 sweeps at leader q (426,825,958). No sub-leader row produced
  by BKZ on either frame. BKZ alone does not cross micro-gaps.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) at 32.4B nodes no find;
  enum250 (cap 426,794,880) at 20.3B nodes no find; dim80x220 certification at 173.4B/200B
  nodes, still no find (inconclusive until budget exhaustion).
- **444/448/460 ILS descents:** still improving most rounds (444: 212.1B q; 448: 272.1B q;
  460: 377.8B q) — steady descent, still far from the server Hermite bound (pre-check rejects).
- **Micro-gap elitists:** unchanged (180 Δ7,207q; 250 Δ25,701q; 160 Δ6,142q) across elitist
  ILS replicas, Wx variants, micro-kick, hybrid, SA3/SA4, prog, BKZ, and enum tracks.
  The incumbent combo per lattice acts as a hard floor for bench-search-based methods.

### 2026-12-29 hourly update #11 — enum/BKZ completions, descent continuations

- **BKZ-7 tours (both complete):** 180 and 250 finished all sweeps at b0 = leader q;
  no sub-leader row produced. BKZ insertion alone does not cross micro-gaps.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) at 38.9B nodes no find;
  enum250 (cap 426,794,880) at 24.9B nodes no find; dim80x220 certification at 180.3B/200B
  nodes, still no find (inconclusive until budget exhaustion).
- **444/448/460 ILS descents:** still improving (444: 212.1B q and relaunched;
  448: 272.1B q; 460: 377.8B q and relaunched) — steady descent, still far from the
  server Hermite bound (pre-check rejects).
- **Micro-gap elitists:** unchanged (180 Δ7,207q; 250 Δ25,701q; 160 Δ6,142q) across elitist
  ILS replicas, Wx variants, micro-kick, hybrid, SA3/SA4, prog, BKZ, and enum tracks.
  The incumbent combo per lattice remains the floor for bench-search-based methods.

### 2026-12-29 hourly update #12 — BKZ completion, enum progress, descent continuations

- **BKZ-7 tours on seeded frames (complete):** 180 finished 3 sweeps at b0 = leader q
  (12,575,592); 250 finished 3 sweeps at leader q (426,825,958). No sub-leader row produced
  by BKZ on either frame. BKZ insertion alone does not cross micro-gaps.
- **Enumeration on seeded frames:** enum180 (cap 12,496,224) at 44.0B nodes no find;
  enum250 (cap 426,794,880) at 28.1B nodes no find; dim80x220 certification at 186.5B/200B
  nodes (93%), still no find (inconclusive until budget exhaustion).
- **444/448/460 ILS descents:** campaign-1 elitists 444: 212.1B q (continuation launched,
  round 0 improved to 203.8B), 448: 252.6B q (continuation launched), 460: 377.8B q
  (continuation running). Steady descent, still far from the server Hermite bound.
- **Micro-gap elitists:** unchanged (180 Δ7,207q; 250 Δ25,701q; 160 Δ6,142q) across elitist
  ILS replicas, Wx variants, micro-kick, hybrid, SA3/SA4, prog, BKZ, and enum tracks.
  The incumbent combo per lattice remains the floor for bench-search-based methods.

### 2026-12-29 hourly update #13 — box takeover, rank66 lottery win, enum220 exhaustion

- **Remote box takeover (15:40 UTC):** a foreign process (`purec_s2_asm` RSA-100 stage-2,
  90 threads, session-1547.scope from 05:40 UTC, /tmp/bench) was consuming ~59 cores of the
  paid 120-vCPU box (load ~177, SSH banner timeouts, fleet starved). Per user directive
  ("take over the whole remote box, use all its resources") it was stopped then terminated;
  load fell to ~80 and enumeration rates recovered. All cores now run Hooiwagen fleet only.
- **Rank66 SVP win (lottery harvest):** idx67 seed1562198, FLINT-LLL screen hit norm 1932,
  Basis.verify q=3,734,641 vs minted fixture, server norm **1933** < leader 1953 →
  Congratulations, SVP Hall of Fame. Entry `5f26ced0…`, evidence
  `evidence/2026-12-29-minted-wins/idx67_seed1562198.html`. New rank66 leader 1933 (ours).
  Systematic filter of all 10,341 lottery-screen hits vs current leaders + probed list
  found this as the only unprobed sub-leader candidate (idx61/71/73 have none in 1.69M seeds).
- **Enumeration:** dim80x220 certification hit its 200B-node budget with found=0 (inconclusive,
  not a certificate). enum180 at 55.6B nodes, enum250 at 35.8B, enum160/210b at ~4.5B — all
  no find. New: enum162 (seeded frame, cap 26,749,183), enum200/270/320 launched on seeded frames.
- **444/448/460 ILS descents:** elitists 444: 203.8B q, 448: 252.6B q, 460: 355.9B q — still descending.
- **Fleet:** refilled to 127 active (screeners to seed 1,723,000 incl. new idx79/83/89,
  leader67 updated to 1933). Hog-free box now at full Hooiwagen saturation.

### 2026-12-29 hourly update #14 — Smith SVP sweep, hall monitor, different-seed descent scans

- **Smith SVP sweep (2026-12-29, live svphalloffame.php):** rank54 **1563** (idx81 seed465189 —
  descended *our own* winning seed deeper than our 1633), rank56 **1599** (idx87 seed106524),
  rank60 **1732** (idx93 seed1338, took it from Brayon 1743), rank64 **1848** (idx128 seed23559;
  Smith notes total ~80s, no fplll/fpylll dependencies). Our SVP leads now only 52@1545, 58@1681,
  66@1933. Lesson (again): a held seed is not safe — rivals descend the same lattice deeper.
- **Seed23559 anatomy:** raw FLINT-LLL min-row norm 3092 (q=9,565,449); our bench MEASURE found
  q=3,415,911 (~his vector) — i.e. 1848 is near that lattice's lambda_1, so sub-1848 almost
  certainly does not exist there. SVP beat is rank-wide: retake on *different seeds/lattices*.
  LLL-only screening structurally misses such winners (descent ratio up to 0.36 in q).
- **SVP hall monitor:** background poller (10-min) diffs parsed leaders vs snapshot
  (`/tmp/svp_monitor.py`, log `/tmp/svp_monitor.log`); explicit pass 1 at 16:10 UTC: no changes.
  Snapshot leaders: 52:1545 ours, 54:1563 Smith, 56:1599 Smith, 58:1681 ours, 60:1732 Smith,
  64:1848 Smith, 66:1933 ours, 70:2007 Brayon, 72:2042 Brayon.
- **Different-seed benchall scans launched:** `seed_descent_scan.py --mode benchall`
  (bench-descend EVERY seed, harvest q <= (leader-1)^2) — 34 remote units + 4 local across
  idx53/59/61/67/71/73/81/87/93/128 (ranks 52/54/56/58/60/64/66/70/72), ranges incl. Smith-seed
  neighborhoods and 1.73M frontier. Early bests are 30–40% above cross-q (volume game; near-miss
  seeds get seq-ils deepening next passes).
- **Pushbuilder fixes:** pushbutton bench needed `stockfree` on PYTHONPATH (hall_assessment);
  prep-step defaults must be rank-aware (25 below rank 440, 200/500 at >=440 — step 200 dies at
  bits 128 on mid ranks). Both patched in `pushbutton.py` + redeployed to remote `~/hwx/pb/`.
- **High-rank seq-ils (from update #13 targets):** remote r166/178/372/388/416/456 + local
  r150/168/172 all in MEASURE stage after fixes.

### 2026-12-29 hourly update #15 — submit-promptly-then-deepen, ops-intel hygiene

- **Doctrine change (screener flow):** descend-then-submit is replaced by
  submit-promptly-then-deepen. A crossing is recorded the moment it is found and
  posted in the next loop cycle; the same seed is then squeezed further (warm
  tighten + elitist ILS) so the posted record is not left shallow. Rationale: while
  descending at leisure, a rival with more compute may post a slightly better vector
  first and the work never appears at all. Implemented as deepen-on-hit in the
  descent scanner (both modes); the lottery screener already flushes hits promptly.
- **Ops-intel hygiene (public repo):** from now on, public docs and commit messages
  omit concrete seeds, elitist norms, scan ranges, and target-gap figures — those
  live only in local/remote runtime logs. Methods and code stay public; hall-posted
  seeds are unavoidably public anyway. No retroactive rewrite of pushed history.
- **Hall monitors (both halls):** leader diffing with own-guard auto-counters
  (never target our own held norms; counters fire only on rival gains) continues;
  descent scans run only against rival-held ranks.
- **Standing campaigns:** seeded-lattice descents, high-rank seq-ils chains, and
  vacant-rank ILS descents continue on the saturated fleet; crossings are verified,
  posted promptly, then deepened per the new flow.

### 2026-12-29 note — rotation basin-escape trials (negative)

- Rival vectors found by global reduction/enumeration sit near-orthogonal to ours
  because they are successive-minima directions of the same lattice — geometry of
  reduced bases, not evidence of an explicit orthogonal-complement method. On a
  mid-rank testbed lattice, plain bench from an LLL frame reproduces the
  rival-class best exactly.
- Huge frame rotations (hundreds of random transvections, all rows free) followed
  by bench all returned the identical incumbent-class best: preparation
  re-reduction collapses rotated frames back to the same basin (consistent with
  earlier basin-hopping negatives). Frame randomization is therefore not a
  basin-escape mechanism for bench search.
- The principled orthogonal escape, if ever needed, is algebraic — enumeration
  with an independence/perpendicularity constraint (survives re-reduction) —
  not frame rotation. Unconstrained enumeration at crossing caps already covers
  independent short vectors on the seeded lattices.

### 2026-12-29 hourly update #16 — harvest posted promptly; separate self-improvement stream

- **Descent-scan harvest (first under submit-promptly-then-deepen):** a contested
  SVP rank was retaken via benchall descent scanning on a fresh seed, verified
  against the minted fixture, and posted the same cycle; a BKZ+enum deepening
  strike on that seed is running to widen the margin. Scan volumes on rival-held
  SVP indices are in the low thousands of seeds; several indices' bests sit within
  a few percent of cross-q (bench class of the rival vectors themselves).
- **Separate self-improvement automation stream** (`self_improve.py`): watches
  leader snapshots for ranks we hold and launches same-seed deepening strikes
  (BKZ + enum at norm-minus-one cap), rate-limited and deduped. This is kept
  strictly separate from hall monitoring/counters, which fire only on rival gains.
- **Higher-rank posture vs the strongest rival:** his flagship ranks are deep-BKZ
  optima — head-on BKZ races there are poor bets with our compute. Winning flank
  strategy stands: vacant ranks (no leader at all), weak/old leaders (strikes),
  SVP mid-ranks (descent volume), and micro-gap seeded lattices (enumeration).
  At small ranks his speed is reproducible with our own bench/BKZ — the losses
  there came from submitting un-descended lottery rows, now fixed by deepen-on-hit.
- **Fleet:** saturated on the taken-over box; monitors on both halls, counters
  own-guarded, scans rival-only.

### 2026-12-29 theory note — flagship ranks, Galois orbits, sieve path

- **Galois-orbit idea (measured negative):** automorphism conjugates of a flagship
  vector are not in the same lattice (the lattices are specific ideals, not
  Galois-invariant), and coefficient-embedding norm is not Galois-invariant
  anyway. Orbit sums/differences do not improve. Closed.
- **Why flagship vectors are strong:** complete block enumeration with extreme
  pruning over very many tours, on ~10^4 core-hours per rank. Our BKZ insertion
  engine is the bottleneck (deep-block tours insert nothing where bench tours
  trivially find combos) — block size alone is not the gap; insertion completeness
  and tour count are.
- **Paths that could plausibly beat flagship optima, ranked:**
  1. Sieve-based BKZ block oracle (pairwise/angular sieve, massively parallel):
     asymptotically superior at large block sizes and the known record-making
     tool at these dimensions. Success testbed: replicate known inserts at small
     rank, then min-row improvement on a flagship seeded frame.
  2. Extreme-pruning enumeration with restarts on progressive-BKZ frames:
     probabilistic lambda_1 hunting far cheaper than exhaustive trees when a
     shorter vector exists.
  3. Module-BKZ over the cyclotomic ring (effective block magnification) —
     heavy implementation; module-LLL as post-polish was already negative.
  4. Exhaustive enumeration at incumbent-minus-one on seeded frames (running):
     budget exhaustion find-free would indicate the flagship vectors are lambda_1
     (closed), in which case flank strategy (vacant/weak/SVP volume) is optimal
     and flagship cores are provably wasted.
- **Automation:** a dedicated 30-minute remote+HoF check task is now scheduled
  (in addition to the 15-minute loop and the 10-minute hall polls), covering
  saturation, hog detection, harvest verification, and rival-only refills.

### 2026-12-29 hourly update #17 — Galois-shadow experiments complete (negative at bench level)

- **Shadow portfolio tests (low ranks + mid-rank seeded-direction test):**
  across seven low-rank testbeds (dozens of shadows) and a mid-rank seeded-frame
  test, mapped preimages never beat the original bench best (ratios >= 1.0;
  exact equality only for 2-power conductors where Galois acts as signed
  permutations). Seeding the original frame with the best shadow preimage
  reproduced the original bench basin almost exactly. Verdict: bench search is
  Galois-covariant in outcome; shadow map-back distortion (mean ~2x in q,
  tail ~6x) taxes any presentation luck. Shadows do not boost bench descent.
- **Remaining live GS test:** exhaustive enumeration inside one shadow lattice
  (tree size is presentation-dependent via the GS profile, unlike bench basins).
  Running at flagship scale; map-back verification is ready if it finds.
- **Automation:** the dedicated 30-minute remote+HoF check is firing on cadence
  (saturation refills, size-checked harvest scan, own-guard submissions).
- **Standing work:** descent-scan volumes on rival-held SVP indices (bests now
  reproduce rival vectors on their own seeds — sub-leader requires luckier seeds),
  BKZ+enum strikes on weak-leader and vacant-adjacent lattices, seeded-lattice
  enumerations at incumbent-minus-one caps, self-improvement deepening enums on
  held ranks (separate stream), and vacant-rank ILS descents (still improving).

### 2026-12-29 theory note #2 — inner vs outer Galois actions, combined forms

- **Stabilizer (inner) group is trivial** on tested lattices (membership scan over
  all Galois conjugates of elitist vectors: only the identity preserves the
  lattice). Hence no in-lattice orbit averaging/summation exists for these
  congruence ideals — the earlier full-orbit sums were invalid (conjugates leave
  the lattice), and stabilizer-restricted orbits are empty beyond identity.
- **Outer shadows evaluated as guidance (not replacement search):** seeded
  elitist frame + best shadow preimage row: bench measure reproduced the
  original basin; guided-vs-control enumeration found the identical vector at
  identical cost; guided ILS round 0 trails control trajectory. Shadow
  preimages do not measurably guide bench/enum descent at tested ranks.
- **Remaining combined inner-outer form:** tower-quotient shadows — project to a
  tower layer (trace map to a subfield lattice of smaller dimension), shadow-
  search the quotient cheaply, lift back, and seed. Theoretically coherent
  (tower stratification is the inner avatar; quotient translation is the outer
  avatar on layers), but lifting distortion is uncontrolled and implementation
  cost is high relative to demonstrated GS returns. Deprioritized unless
  enumeration-class evidence (shadow strike at flagship scale) turns positive.
- **Resource doctrine unchanged:** proven producers (descent-scan volume,
  BKZ+enum strikes on weak/vacant lattices, seeded enumerations, self-improve
  deepening) keep the cores; theory experiments must beat control trajectories
  on small testbeds before earning fleet time.

### 2026-12-29 theory note #3 — symmetrized metric (all-embeddings form)

- Bench "tower" prep is a grid-transpose coordinate permutation (prep only),
  not algebraic subfield decomposition; and trace-projection quotients of
  congruence ideals are informationless (measured: trace image is a scaled
  full ring). Tower-quotient shadows via trace are therefore dead.
- The symmetrized alternative: replace the coefficient metric by the
  Galois-averaged form Q = sum_a M_a^T M_a over all embeddings/shadows.
  Q is invariant under every Galois coefficient map (outer actions become
  isometries of the symmetrized metric — the direct-sum orbit lattice's
  block permutations made intrinsic), and Q decomposes by conductor strata
  (the tower avatar inside the form). Enumeration in Q-metric searches
  balanced vectors directly in original coordinates — no map-back distortion.
- Prototype enumerator built (Gram-input Q-enum, identity-metric sanity exact
  vs the production enumerator) and hunting on a mid-rank elitist lattice at
  symmetrized-cap below the incumbent: any find is checked in the original
  metric (guidance signal if below the original bench best; a record if below
  the crossing cap).
- Guided-ILS trajectory test (shadow-seeded elitist frame) is behind control
  at round 0; verdict after further rounds.
