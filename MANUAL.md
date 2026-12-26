# Hooiwagen field manual

This manual is for a new operator who needs to run Hooiwagen, benchmark a fixture, verify an exact minimum, and report a Hall result without help from the person who built the repository. Every path below is relative to a checkout of the `main` branch unless stated otherwise.

The commands in the first-run and verification sections were exercised on macOS arm64 with Python 3.14.6, NumPy 2.4.4, python-flint 0.9.0, and the Apple C++ compiler. Linux works the same way once a C++17 compiler and Python environment are installed. Timings are machine-dependent; correctness checks are not.

## 1. The short version

```sh
git clone --branch main \
  https://github.com/sashakolpakov/hooiwagen.git hooiwagen
cd hooiwagen

python3 -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy python-flint

export HOOIWAGEN="$PWD"
export SUBMISSIONS="$HOOIWAGEN/code/experiments/coefficient-prime-panels/darmstadt/submissions"
export STOCK="$SUBMISSIONS/benchmark-runs/2026-12-17/stock-free-hall"

cd "$STOCK"
python3 benchmark.py \
  ../../../inputs/eb99145f2d6ecb386aead52b5f85fc26f60ea4971c6bd07f0377f1c4cb192320.hnf.gz \
  /tmp/hooiwagen-demo \
  --hall both --seconds 60 --nodes 2000000 --tours 1 --widths 30 --progress

python3 ../../../registry.py verify-minima
```

The benchmark writes `/tmp/hooiwagen-demo/result.json`. On the rank-four example above, the SVP hall returns no qualifying vector, the Approx-SVP hall returns a verified vector of squared norm **827621**, and the verified exact minimum is also **827621**. The organizer squared cutoff for SVP is **395116**. The gap is **432505**. This is the normal, useful result: the run produced an Approx-SVP witness and correctly refused to fabricate an SVP witness.

The benchmark's process exit status is `0` if at least one requested hall produced a verified qualifier, and `1` if none did. A `1` can therefore mean "the benchmark ran correctly and found nothing in the requested band"; always inspect `result.json` before treating a nonzero exit as a failure.

## 2. What Hooiwagen does and does not claim

Hooiwagen is an exact lattice-search toolkit. It works with the original organizer integer matrix, called the HNF input, and a signed integer coefficient vector. It can:

- prepare reduced frames while retaining checks against the original HNF;
- enumerate a complete closed ball in an original input basis;
- return signed coordinate vectors and exact squared Euclidean norms;
- count complete shells;
- verify membership, determinant, norm, cutoffs, and archived proofs;
- record full-input exact minima separately from Hall qualification.

An ordinary `benchmark.py` run is a finite scheduled search. It can return a vector that qualifies for a Hall, and it can finish its whole schedule. Finishing a schedule is **not** a proof that no shorter vector exists. A timeout, node limit, wall limit, or arithmetic guard is not a lower bound either.

An exact minimum is a separate mathematical claim. It must have a complete proof on the **full original HNF**, and it must pass `registry.py verify-minima`. Unless that proof exists and is recorded, describe a vector as a found candidate or a Hall qualifier, not as the shortest vector in the lattice.

The cutoff and the minimum are independent facts:

- The organizer cutoff decides whether a vector is admitted to a Hall.
- The exact minimum is the least squared norm of any nonzero vector in the whole lattice.
- For some inputs, especially in even ranks such as 2, 4, and 6, the SVP cutoff is below the exact minimum. No nonzero vector can qualify for SVP on such an input.
- A vector above the SVP cutoff can still be the exact minimum. Record the exact minimum as an exact minimum; do not claim it is an SVP entry.

## 3. Installation and dependencies

### 3.1 Required software

You need:

- Python 3.10 or newer. Python 3.14.6 was used for the checked commands.
- NumPy and python-flint. `python-flint` is imported as `flint`.
- A C++17 compiler reachable as `c++` (or passed with `--compiler`).
- Enough free disk space for the output directory and the registry archives.
- A shell such as `sh`, `bash`, or `zsh`.

GMP development headers are needed only for the standalone GMP-using preparation or search sources such as `gram_hnf.cpp`; the stock-free benchmark builds its own three C++ workers and does not need `libgmp-dev` for those workers. On Debian/Ubuntu a complete development setup is:

```sh
sudo apt-get install build-essential libgmp-dev python3 python3-venv python3-pip
```

On macOS with Homebrew:

```sh
xcode-select --install
brew install gmp
```

Install the Python packages inside a virtual environment:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy python-flint
python -c 'import numpy, flint; print(numpy.__version__, flint.__version__)'
```

`python-flint` provides FLINT's exact determinant and polynomial routines. The Python runner also invokes the compiler directly, so do not run the benchmark in an environment that hides `c++`.

### 3.2 Optional comparison tools

These are useful for independent cross-checks but are not required for `benchmark.py` or the certificate verifier:

- fplll 5.5.0, for a stock proved-SVP comparison and for exact closed-ball comparisons.
- PARI/GP, for separate enumeration controls in some recorded experiments.
- The SQLite command-line shell. Python's built-in `sqlite3` module is enough for the checks in this manual.

Do not install tools just to make a benchmark run. The stock-free Hooiwagen runner is designed to use its own C++ workers plus GMP, FLINT, and NumPy.

### 3.3 Check the checkout

From the repository root:

```sh
export HOOIWAGEN="$PWD"
export SUBMISSIONS="$HOOIWAGEN/code/experiments/coefficient-prime-panels/darmstadt/submissions"
export STOCK="$SUBMISSIONS/benchmark-runs/2026-12-17/stock-free-hall"

ls "$STOCK/benchmark.py"
ls "$SUBMISSIONS/registry.py"
python3 "$SUBMISSIONS/registry.py" --help
```

If those files are absent, you are either in the wrong checkout or on a branch that predates the submission tools. Fetch and check out `main` before continuing.

## 4. Repository map

The paths below are the ones an operator normally needs.

| Path | Purpose |
|---|---|
| `README.md` | Project overview and headline results |
| `MANUAL.md` | This manual |
| `code/experiments/coefficient-prime-panels/darmstadt/README.md` | Detailed experiment notes and replay instructions |
| `code/experiments/coefficient-prime-panels/darmstadt/submissions/inputs/` | Original organizer HNF fixtures, often gzip-compressed |
| `.../darmstadt/closed_ball.cpp` | Independent integral closed-ball enumerator |
| `.../darmstadt/submissions/entries.sqlite3` | Signed-word and Hall-observation registry |
| `.../submissions/certified-minima.sqlite3` | Verified exact-minimum index |
| `.../submissions/certified-minima/minima.jsonl` | Source manifest for exact minimum certificates |
| `.../submissions/certified-minima/sources.json` | Index of archived proof assets |
| `.../submissions/certified-minima/assets/` | Archived proof receipts and scripts |
| `.../submissions/certified_minima.py` | Manifest exporter and proof verifier |
| `.../submissions/registry.py` | Main registry command-line tool |
| `.../submissions/CERTIFIED-CUTOFF-COMMENTS.csv` | Generated above-cutoff explanations |
| `.../submissions/benchmark-runs/2026-12-17/stock-free-hall/benchmark.py` | Portable benchmark runner |
| `.../stock-free-hall/README.md` | Runner notes and replay recipes |
| `.../stock-free-hall/run.py` | Alternative stock-free hall run entry point |

The `submissions/` directory is the operational root for Hall and certificate workflows. The `stock-free-hall/` directory is the operational root for the portable benchmark runner.

## 5. Inputs, coordinates, and basic vocabulary

### 5.1 The input

A fixture describes a full-rank integer matrix in organizer HNF form. The runner accepts either a plain HNF file or a `.hnf.gz` gzip file. The `index` is the cyclotomic conductor, and the `seed` identifies the organizer's generated input. A rank-four fixture can be as small as a few dozen bytes after compression; high-rank inputs can be much larger.

Never edit an input file in place. If you decompress a fixture, keep the original bytes and check the SHA-256 digest of the uncompressed HNF. The digest is the input's primary identity in the registry and receipts.

To inspect the rank-four example:

```sh
cd "$SUBMISSIONS"
python3 - <<'PY'
from gzip import open as gzopen
from pathlib import Path
from verification import Basis

path = Path('inputs/eb99145f2d6ecb386aead52b5f85fc26f60ea4971c6bd07f0377f1c4cb192320.hnf.gz')
basis = Basis.read(gzopen(path, 'rb').read())
print('rank    =', basis.rank)
print('index   =', basis.index)
print('seed    =', basis.seed)
print('sha256  =', basis.sha)
print('det     =', basis.column[0])
PY
```

Expected output for that fixture:

```text
rank    = 4
index   = 8
seed    = 2
sha256  = eb99145f2d6ecb386aead52b5f85fc26f60ea4971c6bd07f0377f1c4cb192320
det     = 633815382713
```

The digest of the compressed file is not the input digest used by the registry. Hash the uncompressed HNF contents.

### 5.2 Squared norms and cutoffs

Every vector length discussed in cutoffs and comparisons is a squared Euclidean norm in the original physical coordinates. If a vector is \(v\), its squared norm is

\[
q = \sum_i v_i^2.
\]

The SVP Hall accepts a nonzero vector only when `q` is at most the organizer's SVP squared cutoff. The Approx-SVP Hall accepts a vector only when `q` is above the SVP cutoff and at most the Approx-SVP cutoff. In `benchmark.py` these appear as bands:

- SVP: `0 < q <= svp_q_max`
- Approx-SVP: `svp_q_max < q <= approx_q_max`

The runner computes the organizer SVP cutoff from the rank and determinant using the high-precision Gaussian-based formula in `hall_assessment.py`. `Basis.cutoff` is the Approx-SVP cutoff, not the SVP cutoff. Always read the explicit receipt field `organizer_svp_q_max` for the SVP value.

For the rank-four example, the receipt reports:

```text
organizer_svp_q_max    = 395116
organizer_approx_q_max = 12738003
exact minimum q        = 827621
```

Thus the exact minimum is above the SVP cutoff. No vector on this input can be an SVP qualifier.

### 5.3 Three different facts

Keep these separate in notes, comments, and reports:

1. **Verified qualifier**: a signed vector exists, passes exact membership and norm checks against the original HNF, and lies in the requested Hall band.
2. **Certified exact minimum**: a complete proof on the full original HNF establishes that `q` is the least nonzero squared norm.
3. **Finite search result**: a bounded run found or did not find a vector under a schedule. Absence of a vector under a finite schedule is not a lower bound.

A single input can have a certified exact minimum that is above the SVP cutoff. It then has no possible SVP qualifier. That fact belongs in the exact-minimum record and in the cutoff comment, not in a fictional Hall submission.

## 6. First benchmark, step by step

The portable runner is in:

```text
.../submissions/benchmark-runs/2026-12-17/stock-free-hall/benchmark.py
```

Use a fresh output directory. The runner creates the directory and refuses to reuse an existing one.

```sh
cd "$STOCK"
rm -rf /tmp/hooiwagen-demo
python3 benchmark.py \
  ../../../inputs/eb99145f2d6ecb386aead52b5f85fc26f60ea4971c6bd07f0377f1c4cb192320.hnf.gz \
  /tmp/hooiwagen-demo \
  --hall both \
  --seconds 60 \
  --nodes 2000000 \
  --tours 1 \
  --widths 30 \
  --progress
```

`--progress` writes stage updates to standard error. The final line printed to standard output is a short summary containing the outcome, rank, squared norms of returned qualifiers, and total CPU/wall times.

The exact output directory is also the durable record. Inspect it with:

```sh
find /tmp/hooiwagen-demo -maxdepth 3 -type f -print | sort
```

A successful run normally contains:

- `result.json`: the complete structured receipt;
- `initial.basis`: the verified starting frame, when preparation produced one;
- `approx/vector.txt`: a verified Approx-SVP vector, when one was found;
- per-stage files such as `approx/width-4/trace.log` and basis checkpoints.

Do not move or delete an output directory until you have archived the receipt or extracted the fields you need.

### 6.1 Reading the receipt

A compact way to inspect the important fields is:

```sh
python3 - /tmp/hooiwagen-demo/result.json <<'PY'
import json
import sys

result = json.load(open(sys.argv[1]))
for key in (
    'rank', 'index', 'seed', 'input_sha256', 'hall', 'support',
    'metric', 'budget_seconds', 'widths', 'tours', 'nodes_per_window',
    'organizer_svp_q_max', 'organizer_approx_q_max', 'outcome',
    'total_cpu', 'total_wall',
):
    print(f'{key}: {result.get(key)}')
for name, hall in sorted(result.get('halls', {}).items()):
    qualifier = hall.get('qualifier')
    print(f'{name}: outcome={hall.get("outcome")} q={qualifier["q"] if qualifier else None}')
PY
```

The fields that matter most are:

| Field | Meaning |
|---|---|
| `input_sha256` | SHA-256 of the uncompressed organizer HNF; check it against your source record |
| `rank`, `index`, `seed` | Organizer fixture identity |
| `hall` | Requested hall(s): `svp`, `approx`, or `both` |
| `organizer_svp_q_max` | Squared SVP admission cutoff |
| `organizer_approx_q_max` | Squared Approx-SVP admission cutoff |
| `targets` | Actual integer bands used for each named hall |
| `support` | Number of original coordinates retained in the search frame |
| `metric` | `physical` or `centered` search representation |
| `basis_source` | `cold HNF`, `provided`, or `resumed precision` |
| `preparation` | Preparation stages, return codes, CPU, wall, diagnostics |
| `stages` | Search stages with schedule parameters and return codes |
| `qualifier` | Verified hall qualifier, if one was found |
| `outcome` | What happened overall |
| `total_cpu`, `total_wall` | Total process CPU and elapsed wall seconds |

Inside a hall result, `qualifier.q` is the exact squared norm. `qualifier.word` is the signed coordinate vector. `best_native` can be a shorter or non-qualifying word observed during a search; it is not a Hall qualifier unless it is also in the requested band and passes verification.

The main outcome strings in `benchmark.py` include:

- `verified qualifier`
- `verified qualifiers in both halls`
- `completed finite schedule`
- `wall limit during search`
- `native arithmetic guard during search`
- `see individual hall outcomes`
- `see shared search and individual hall outcomes`
- compiler failures such as `compiler error` and `compiler wall limit`

The first two indicate a verified vector in at least one requested hall. The third says the schedule finished; it does not prove a minimum. The wall-limit and arithmetic-guard outcomes say the search stopped before finishing. Neither gives a lower bound.

### 6.2 The expected result for the rank-four fixture

On the example command, the run completes quickly. The important facts are:

- the SVP hall has `qualifier = null` and `outcome = completed finite schedule`;
- the Approx-SVP hall has a verified qualifier with `q = 827621`;
- the exact minimum in `certified-minima/minima.jsonl` for `(rank, index, seed) = (4, 8, 2)` is also `827621`;
- the SVP cutoff is `395116`, so the minimum is `432505` above the cutoff.

The SVP hall may still report a `cross_qualifier` or `best_native` observation of the same vector. That is an outside-band observation from the shared frame, not an SVP qualification. The decision is made by the target band and the `qualifier` field.

## 7. Running a real benchmark

### 7.1 Command form

```text
python3 benchmark.py FIXTURE OUTPUT [options]
```

`FIXTURE` is a literal organizer HNF or a gzip-compressed HNF. `OUTPUT` is a new directory. Important options:

| Option | Effect |
|---|---|
| `--hall {svp,approx,both}` | Choose the target hall. Default is `svp`. |
| `--q-max N` | Tighten the cap for the single named hall. Not allowed with `--hall both`. |
| `--svp-q-max N` | Tighten the SVP target cap without changing the Approx-SVP cap. |
| `--approx-q-max N` | Tighten the Approx-SVP target cap. |
| `--expect-sha256 HEX` | Refuse to run if the uncompressed input differs from this digest. |
| `--basis FILE` | Start from a verified full basis paid for before this run. The receipt marks `basis_source=provided`. |
| `--resume-precision FILE` | Resume cold preparation from the checked checkpoint recorded in an earlier receipt. |
| `--metric {physical,centered}` | Select the search representation. `centered` requires a prime or twice-prime conductor. The output vector is still checked in physical coordinates. |
| `--support N` | Restrict the search frame to the first `N` physical coordinates. |
| `--prefix-margin N` | Price an exact sufficient even-coordinate prefix and add `N` coefficients. |
| `--prefix-headroom K` | Price the prefix against the chosen cutoff divided by `K`. |
| `--widths W [W ...]` | Projected widths to try in order. Default: `30 42 52 64 80 92`. |
| `--tours T` | Number of projected tours per width. Default is `3`. |
| `--nodes N` | Node limit per window per tour. Default is `2500000`. |
| `--seconds S` | Overall wall-clock budget in seconds. Default is `600`. |
| `--compiler CMD` | Compiler to invoke. Default is `c++`. |
| `--workers DIR` | Reuse precompiled workers after checking their build receipt. |
| `--wide-rows` | Use checked 128-bit arithmetic in the preparation worker. |
| `--wide-search` | Use checked 128-bit arithmetic in the search worker. |
| `--shared-search` | In a `--hall both --wide-search` run, observe both hall bands in one search. |
| `--live-prime-phase` | Add exact phase scoring for conductors with one odd prime factor. Requires `--wide-search`. |
| `--window-order {ascending,spread,bitrev}` | Window visit order: ascending, head/tail-first spread, or dyadic bit-reversal (`bitrev`, the campaign default). Spread/bitrev require `--wide-search`. |
| `--tower-order` / `--tower-step D` | Prep-only tail-grid coordinate order; see §8.5. Try-both arm, never combined with `--resume-precision`. |
| `--gmp-rows` | GMP arbitrary-precision rows in preparation (no fixed row-bit limit). Use for large-input cold preparation. |
| `--progress` | Print completed preparation and search stages to standard error. |

### 7.2 Choose a budget you can explain

A good benchmark records why it used its settings. At minimum record:

- input SHA-256 and fixture identity;
- hall or halls;
- exact target cap or organizer cutoff;
- support and metric;
- whether the basis was cold or supplied;
- widths, tours, nodes per window, and wall budget;
- compiler and platform;
- whether the schedule completed or was stopped;
- all returned qualifiers and their exact norms;
- total CPU and wall time.

`--seconds` is the wall deadline for compilation, preparation, and search together. In a two-hall run without shared search, preparation happens once and the remaining wall budget is divided between the two hall searches. If the first search finishes early, the second one can use the remaining time. The receipt records the actual budget and actual outcome, which is why you should not reconstruct a comparison from the command line alone.

Node and tour limits control how much finite work each width performs. A width that is too small may not expose a useful direction. A width that is too large costs more per tour. The recorded experiments use increasing width lists to give the runner both cheap and rich frames. For a first test, use one or two widths and short budgets. For a serious comparison, predeclare the full list and budget before running and do not tune the settings after seeing the winner.

### 7.3 What to do with a result

If a hall has `qualifier`, the returned word has passed the runner's checks. Treat it as a verified candidate or qualifier, archive `result.json`, and import it through the registry workflow before using it in a public report.

If the result is `completed finite schedule`, you may report that the finite schedule completed and returned no qualifier in that band. You may not report a minimum or a lower bound from that run alone.

If the result is `wall limit during search` or `native arithmetic guard during search`, report the bounded attempt and the last completed stage. If the wide worker saved a checked `guard_checkpoint`, the receipt names it. You can pass that basis file to a later run with `--basis`.

If a run fails while preparing the basis, the receipt may contain an `auxiliary_checkpoint`. Use `--resume-precision /path/to/result.json` with the same fixture and metric to continue without paying for the completed stages again. Check the receipt for the checkpoint's digest and the exact support it belongs to.

## 8. Benchmark design and reproducibility

### 8.1 A minimal reproducible protocol

Write down the protocol before running:

1. Pin the fixture by uncompressed SHA-256.
2. Choose the hall and do not change it after seeing results.
3. Decide whether you are timing cold preparation, a supplied basis, or a resumed preparation. These are different measurements; do not mix them.
4. Set a wall budget, widths, tours, and node limit that are identical across compared arms.
5. Run each arm on the same machine class and record the platform. Use separate fresh output directories.
6. Record both CPU and wall time. Compilation, preparation, search, and verification costs belong in the receipt.
7. Report all runs, including timeouts and no-qualifier runs.
8. If the question is about a fastest path to a vector, compare the same target band and include the setup cost that was actually paid.

For repeatable comparisons, use at least three fresh runs and report the median plus the individual receipts. Do not compare the best of three runs against a single run. Do not silently drop a timeout.

### 8.2 Supplied basis versus cold preparation

`--basis FILE` is for measuring search from an already prepared, verified basis. The receipt sets `basis_source=provided`. A cold run starts from the organizer HNF and pays preparation time. A cold run is the right choice when you want an end-to-end claim from the original input. A supplied-basis run is useful for isolating search cost or continuing an earlier stage. If you compare them, say which one paid for basis preparation.

A basis used with `--basis` must be compatible with the fixture and support. The runner verifies the frame before searching. A stale or wrong-dimensional basis is rejected rather than silently accepted.

### 8.3 64-bit and 128-bit arithmetic

Some large coefficients overflow ordinary 64-bit native arithmetic. The runner checks this and can report an arithmetic guard. `--wide-rows` uses checked 128-bit row arithmetic in preparation. `--wide-search` uses checked 128-bit arithmetic in the search worker.

The two flags solve different overflow locations. Start with the narrow defaults. If preparation guards, consider `--wide-rows`; if the wide search guards, use `--wide-search`; for large shared two-hall searches, `--shared-search` additionally requires `--wide-search`. Record which extra flags were used. Keep wide runs in separate output directories from narrow runs.

### 8.4 Centered metric

`--metric centered` searches in the cyclic quotient representation on conductors that are prime or twice prime. The worker still verifies returned words against the literal physical organizer HNF. Use the physical metric when you need a default assumption that works on every conductor, and check the conductor premise before selecting centered. The receipt records the metric, so two results should not be compared across metrics unless the comparison explicitly says so.

Measured (22 Dec 2026, tightened-cap trials on 222-446-0, 226-454-0, 228-458-0, 238-478-0): centered+`--live-prime-phase` won on 1 of 4 inputs against the physical incumbent and still missed its cap there. Treat centered as a try-both arm alongside physical, keep the smaller verified `q`; do not make it the default. See `notes/benchmark-runs/centered-live-tightened-2026-12-22.md`.

### 8.5 Preparation order (`--tower-order`, `--tower-step`)

`--tower-order` permutes tail coordinates during **preparation only**: the stage-wise reduction sees a grid order (`step` = smallest factor of `support−1`), then the permutation is cleared and search runs in natural coordinates, so trace words verify directly against the original HNF. `--tower-step D` uses an explicit grid step `D` (for example a conductor relative degree `φ(m)/φ(m')`) on the ragged tail grid; column 0 always stays fixed, because the HNF `lift` needs it.

Measured fairly (same schedule, verified `q`, six inputs): tower order wins −15.2% (220-253-0) and −48.3% (220-726-0), loses +10% to +18% on three others, ties once. Conductor steps (`--tower-step 2/10/11`) beat baseline on 4/4 tested inputs but beat the auto grid on only 1/3. Neither is a decoder — cut width stays `q0` in every order (`notes/LISTED_LATTICE_CUT_WIDTH.md`) — they are frame-diversity arms. Retained rule: try baseline and at least one alternate preparation order, keep the smaller verified `q`. Do not combine tower order with `--resume-precision` (rejected) or rely on it with `--basis` (preparation is skipped, so it has no effect).

Historical bug, fixed 23 Dec 2026: an earlier version applied the permutation before `prepare()` without unpermuting inside it, so `lift()` failed (`Saved precision stage failed auxiliary HNF membership`). If you see that error with a tower flag on an old checkout, update; do not work around it by permuting inputs by hand.

### 8.6 BKZ preprocessing of a terminal frame, then escalate

At vacancy ranks (≥442) preparation dominates the budget and the first search stages land far above cutoff. The measured working chain (442-443-0, 23 Dec 2026) is:

1. Cold run to a completed width stage; keep its `terminal.basis`.
2. BKZ-reduce that frame externally, then relaunch with `--basis <bkz frame>`.
3. Escalate widths/tours from the best terminal or tour checkpoint, one 3600 s round at a time, until `qualifier` appears.

Round results on 442-443-0 (best verified `best_phase`): 7.11e12 (cold schedule) → 2.14e12 (one stage from BKZ-20 frame) → 1.50e12 (escalation) → 9.20e11 → 5.37e11 → 3.64e11 → 2.77e11 → 2.07e11 → **181,822,971,283 qualifier** (below the 204,790,902,469 cutoff). Full protocol and costs: `TECHPLAN.md` S13/S14, case study in §10.4.

fplll CLI notes (5.4.5, remote host): input must be the bracket format `[[..] [..]]` (no commas, no header row counts); `-f dd` is not compiled for BKZ and `-f double` can diverge (`infinite loop in babai`) — use `-f mpfr -p 256`. Always put `-bkzmaxtime` well inside any `timeout` wrapper: an external kill loses the whole basis file (0 bytes), while the internal cap flushes a partial basis. Convert the bracket output back to plain rows before passing it as `--basis`.

### 8.7 Unit and proof checks

After changing code or before a long benchmark session, run the verifier tests from the submissions directory:

```sh
cd "$SUBMISSIONS"
python3 -m unittest -v
```

The certificate index can be checked more quickly with:

```sh
python3 "$SUBMISSIONS/registry.py" verify-minima
```

`verify-minima` validates the complete manifest, proof assets, archived receipts, witness membership, shell inventories, and database consistency. It is not the same as running all unit tests.

### 8.8 Which parts of the production pipeline are Hooiwagen methods

The campaign pipeline (cold prep → projected tours → BKZ frame → escalate) mixes Hooiwagen-native machinery with one external tool. Be precise about which is which when reporting provenance:

| Step | Method | Home | Status |
|---|---|---|---|
| Exact integer carry preparation | Hooiwagen fraction-free Gaussian carry on the literal organizer HNF (`mpz_class` GMP rows; checked-128-bit variant under `--wide-rows`) | `benchmark.py: prepare()`, `gram_gmp_rows.cpp` | every cold run |
| Prep-only tower permutation | Tail-grid coordinate order during preparation only, cleared before search (`tower_perm_coords`) | `benchmark.py:684`, `--tower-order` / `--tower-step` | try-both arm (§8.5) |
| Projected tours | Projected window tours over the prepared frame; a tour with zero insertions ends the width early (local optimum) | `observed_tours_wide_rows.cpp` (`if (improved==0) break`) | default search |
| Dyadic packet window order | Bit-reversal (van der Corput) window order: head/tail windows first, then dyadic bisection | `window_starts(..., bitrev)` in `observed_tours_wide_rows.cpp`, `--window-order bitrev` | campaign default, try-both vs ascending/spread |
| Centered quotient + live phase grading | Search in the centered cyclic quotient with exact phase grades for prime-power conductors | `phase_grades()`, `live_phase_layout()`, `--metric centered --live-prime-phase` | try-both, prime/twice-prime conductors only (§8.4) |
| Signed physical readout | Every returned word is reconstructed in original coordinates and checked with `Basis.verify` against the literal HNF | `verification.py: Basis.verify`, `benchmark.py: verified_frame()` | every qualifier, no exceptions |
| Tightened-cap record protocol | Relauch with cap = incumbent/leader − 1 (`--approx-q-max` / `--svp-q-max`) so any new qualifier is automatically a record | campaign protocol (§8.6, §10.4) | operational, not an algorithm |

**Not Hooiwagen:** the BKZ frame step (§8.6) shells out to the stock fplll CLI via `progressive_bkz.py`. It is frame surgery between Hooiwagen searches — adopted only when its frame beats its input frame (completed tours only). The exact rational LLL in `notes/q3329-experiments/exact_lll.cpp` is also a generic algorithm (ours, but not a tower method); it exists because stock fplll LLL loops in Babai rounding on badly scaled Construction-A bases. Never describe a BKZ-frame result as Hooiwagen-only unless the whole chain contains no stock basis.

**Unattended ladder — `auto_hunt.py`.** For a single new lattice, `stock-free-hall/auto_hunt.py` ingests the HNF, resolves the cap (registry cutoffs, `--leader-q` record mode, or `--cap`), and runs the arms above in order — cold physical bitrev → centered+live (when eligible) → tower-order → spread → BKZ-40 frame → escalated tightened round — verifying every qualifier with `Basis.verify` and stopping when the cap is met. It writes an `auto_hunt_summary.json` receipt and never submits anything itself.

```sh
cd "$STOCK"
python3 auto_hunt.py /path/to/input.hnf.gz --hall approx --leader-q 5096281 --dry-run
python3 auto_hunt.py /path/to/input.hnf.gz --hall svp --out /tmp/hunt-svp
```

## 9. Exact certification

### 9.1 What counts as an exact certificate

An exact-minimum certificate establishes the least nonzero squared norm over the entire original input lattice, not merely over a search window or reduced basis. The manifest requires:

- `domain` equal to `full_original_hnf`;
- the exact input digest `hnf_sha`;
- rank, conductor index, and seed;
- `minimum_q`, the certified least squared norm;
- a signed witness and its digest;
- a `proof_kind` recognized by `certified_minima.py`;
- a signed shell and its digest where the proof kind requires a complete shell;
- one or more archived `proof_sources` in `sources.json`;
- a proof-specific receipt that reaches completion and agrees with the manifest.

The current verifier accepts these proof kinds:

- `proved_one_vector`: a stock fplll proved shortest-vector stage plus original full-basis checks and independent replay.
- `archived_closed_ball`: a completed archived closed-ball run with the full signed inventory.
- `rank_four_rotation_basis`: a rank-four rotation shell whose determinant and Gram bound certify the full first shell.
- `streamed_reference_ball`: a completed streamed reference-ball receipt with its signed shell.
- `sharded_rotation_ball`: a completed sharded rotation proof with recorded shard caps.
- `published_dyadic_ball`, `published_rotated_ball`, `published_non_dyadic_ball`: archived published-ball proof patterns.
- `hnf_only_control_ball`: an HNF-only control-ball proof.
- `signed_isometry_transfer`: a transfer proof whose source, permutation, and target all pass the recorded checks.

The verifier is strict on purpose. If your proof does not match one of these patterns exactly, it is rejected rather than treated as a weaker certificate. Adding a new proof kind requires adding a verifier branch in `certified_minima.py`; never invent a new proof kind only in the manifest.

### 9.2 The files you will edit

The certificate source of truth is:

```text
certified-minima/minima.jsonl
certified-minima/sources.json
certified-minima/assets/
```

`certified-minima.sqlite3` is generated. Do not edit it by hand. `sources.json` maps each proof-source digest to an archived file path and its payload digest. `minima.jsonl` has one JSON object per line. `assets/` stores the archived source or receipt bytes, with a filename matching the digest or receipt convention.

Here is the actual rank-four certificate record for `(rank, index, seed) = (4, 8, 2)` on one line (formatting added here for readability):

```json
{
  "rank": 4,
  "index": 8,
  "seed": 2,
  "hnf_sha": "eb99145f2d6ecb386aead52b5f85fc26f60ea4971c6bd07f0377f1c4cb192320",
  "minimum_q": 827621,
  "domain": "full_original_hnf",
  "proof_kind": "rank_four_rotation_basis",
  "producer": "Hooiwagen native rank-four return; exact rotation basis and Gram verification",
  "witness_provenance": "Hooiwagen complete rank-four shell on the original organizer HNF",
  "proof_scope": "complete_signed_first_shell",
  "signed_shell_count": 8,
  "signed_shell": [
    [-846, 46, 310, -117],
    [-310, 117, -846, 46],
    [-117, 846, -46, -310],
    [-46, -310, 117, -846],
    [46, 310, -117, 846],
    [117, -846, 46, 310],
    [310, -117, 846, -46],
    [846, -46, -310, 117]
  ],
  "signed_shell_sha256": "80e40729bf3c9bb9788e62d132a76a8e15ae69a33e4f1b54dac4bdbd1fc08079",
  "witness": [-846, 46, 310, -117],
  "witness_sha": "6d0211dfc8ab936eeea1d91e12b60a49721b924256e0478397eb95db608d71e7",
  "witness_entry_id": "3431027c21cd915518271dcf9bac1e3a5e4905762ac6de6b8e62156dcaaee551",
  "witness_hnf_t0": -235,
  "witness_in_entries": true,
  "hnf_source": "34ec0eeb6e86145868b2dde47b0ed1240379c6a298b64da11b8170b42fc84c94",
  "proof_sources": [
    {
      "id": "24dc617d09ca2c7d4dc271fda93402e352175838a0f2efccb76f504be8c74f66",
      "selector": []
    }
  ]
}
```

The source record in `sources.json` points to the archived native-shell receipt. The verifier uses the record, the source selector, the original HNF, and the manifest together; a witness alone is not enough.

### 9.3 Adding a certificate safely

The safe workflow is:

1. Preserve the original input and record its uncompressed SHA-256.
2. Produce a complete exact proof using one of the supported patterns **and the full-rank original lattice**, not a projected or proper sublattice.
3. Archive the receipt and any needed proof script under `certified-minima/assets/`.
4. Add the archived file's digest and relative path to `sources.json`.
5. Append a complete JSON record to `minima.jsonl`. Include the signed shell for full-shell proofs, the witness, the proof kind, all expected hashes, and the proof source ID/selector.
6. Rebuild and verify:

   ```sh
   cd "$SUBMISSIONS"
   python3 registry.py rebuild-minima
   python3 registry.py verify-minima
   python3 registry.py summary
   ```

7. If the certificate changes cutoff comments or standings, also rebuild the Hall registry:

   ```sh
   python3 registry.py rebuild
   python3 registry.py summary
   ```

`rebuild-minima` rewrites the separate minimum database from the manifest and proof archive. `verify-minima` independently checks the result and archives. A failure message names the mismatching field, missing source, unsupported kind, incomplete shell, wrong source selector, or bad digest; fix the manifest or archive rather than disabling the check.

If you are verifying a certificate someone else supplied, do not copy their witness into `manufactured` or handwritten evidence files. Run their proof receipt through `verify-minima`, inspect the proof kind, and check that the archived source is the origin of the claimed shell and witness.

### 9.4 Rank-four proof note

The rank-four certificate is compact because rotations of one short signed vector generate a full-rank basis of the same determinant as the original HNF. The verifier checks:

- the rotation set and its signs;
- that each vector lies in the original lattice with squared length `q`;
- that the determinant magnitude equals the original determinant;
- that the rotation Gram form, using a Gershgorin bound, forces every coefficient vector other than zero or a signed unit to have squared norm strictly above `q`.

Together these facts prove the full signed shell and exclude shorter nonzero vectors without enumerating an unbounded ball. This is why the rank-four examples can be certified exactly with very small receipts. Do not imitate this pattern at other ranks unless you also have the corresponding determinant and exclusion argument verified.

## 10. The registry and cutoff comments

### 10.1 What the registry stores

The main registry lives in `entries.sqlite3` and records signed words, inputs, source groups, trial receipts, Hall observations, and method credit. `registry.py` is the supported interface. The table summaries are generated views; the source data and keyword provenance remain in the database and archives.

Useful commands, run from `$SUBMISSIONS`:

```sh
python3 registry.py summary
python3 registry.py queue
python3 registry.py list --rank 4 --index 8 --seed 2
python3 registry.py list --qualified
python3 registry.py rebuild
python3 registry.py verify
```

`summary` is read-only and quick. `verify` replays exact HNF, norm, cutoff, and file checks and can take much longer. `rebuild` regenerates the database reports, including the cutoff comment sheet, and verifies the hall archive. Use the read-only commands freely; avoid running rebuilds while another process is writing to the same store.

To add one signed vector from a line of production output:

```sh
python3 registry.py add /tmp/word.txt \
  --index 8 --seed 2 --hnf /path/to/original.hnf \
  --method "short method description" \
  --attribution "Your Name" \
  --ideal-use yes \
  --disposition candidate \
  --link "https://example.org/evidence" \
  --note "local reproduction"
```

The input file can be a bracketed vector or a signed JSON document containing an integer array. If you use a signed JSON document with a nested vector, pass `--field FIELD` to name the top-level array field. Use `--disposition research` for exploratory words that are not being proposed for a Hall, `candidate` for a potential Hall entry, and `reference` for published or comparison material.

`add` alone does not make an entry submittable. The queue (`registry.py queue`) reads the `strict_submission_comments` view, which is built during `rebuild` from reviewed acquisitions. To move a new Hooiwagen vector into the queue:

1. Archive the production receipt (`result.json`) under `evidence/<sha256-of-uncompressed-content>.gz` (gzip; the filename is the SHA-256 of the uncompressed bytes, which is what `digest(wire_bytes(...))` checks).
2. Append one line to `acquisition-reviews.tsv` (tab-separated: `entry_id`, observation `source_sha`, `hooiwagen_only`, reason, supporting evidence SHA). Do not claim `hooiwagen_only` for a result whose chain includes a stock basis — use `stock_in_chain` and say so.
3. Run `python3 registry.py rebuild` (verifies every archived vector; minutes at current size).
4. Confirm with `python3 registry.py queue` that your rank/index/seed appears.

The organizer submission itself is a manual web step. After the organizer accepts, record it with `registry.py record-status` (date + receipt reference). Until then describe the vector as a queued candidate, not an accepted Hall entry.

Repository note: `entries.sqlite3` passed GitHub's 100 MB file limit in Dec 2026 (117 MB) and is therefore excluded from git history; it is regenerable with `rebuild`. Commit the vector file, evidence, review line, and regenerated reports instead. Check `git status` and stage files explicitly — background watchers and rebuilds rewrite derived files.

### 10.2 Cutoff comment sheet

`CERTIFIED-CUTOFF-COMMENTS.csv` is generated during `registry.py rebuild`. Its columns are:

```text
hnf_sha,hall,rank,idx,seed,scope,cutoff_q,minimum_q,gap_q,certificate_id,proof_url,submission_comment
```

For each input and hall where the certified minimum is above the hall cutoff, the comment states the exact minimum, the organizer cutoff, the positive gap, and the no-qualifier conclusion. For example, the row for the rank-four `(4,8,2)` input contains:

```text
cutoff_q   = 395116
minimum_q  = 827621
gap_q      = 432505
comment    = "... No vector on this input can qualify for SVP. ..."
```

The row is not a Hall entry. It is a generated explanation that the input has an exact certificate and cannot produce a vector in that band. The comment text links to the certificate archive and should be reproduced with the same certificate ID and proof URL when quoting it.

### 10.3 The cutoff policy in plain language

For the Darmstadt challenge, the published SVP radius is an admission cutoff, not a claim that every input has an admissible nonzero vector. Hooiwagen treats the cutoff as follows:

- **Admission:** a vector is eligible for SVP only if its exact squared norm lies in the SVP band. A vector with a larger norm is not an SVP entry, regardless of whether it is shortest.
- **Exactness:** if a complete full-input proof shows the least nonzero squared norm is above the SVP cutoff, then no nonzero vector can satisfy the SVP admission rule on that input.
- **Recording:** put the exact minimum in `certified-minima/minima.jsonl` and its database; put the cutoff/minimum/gap and explicit no-qualifier statement in the cutoff comment sheet. Do not lower the cutoff, do not manufacture a synthetic vector, and do not submit an above-cutoff vector as a qualifying SVP entry.
- **Reporting:** state both values together, for example: “The certified shortest squared norm is 827621; the SVP squared cutoff is 395116, so no vector on this input qualifies for SVP. The exact minimum is 432505 above the cutoff.” Link the certificate ID or proof archive.

This makes the exact minimum visible for scientific comparison while keeping Hall qualification honest and reproducible.

### 10.4 Worked example: filling the rank-442 Approx-SVP vacancy

Rank 442 (index 443, seed 0) had no public Approx-SVP posting. The organizer Approx cutoff is 204,790,902,469, so any verified word at or below it fills the vacancy — no leader to beat. Protocol that worked (§8.6, `TECHPLAN.md` S13/S14):

1. Cold physical run (`--gmp-rows --wide-search`, widths 30/42/54, tours 3): preparation alone took 177 stages / 758 s under load; the 1200 s budget died in width 42 with best verified ≈6.48e14.
2. Relaunch from the width-30 terminal with `--basis` (3600 s): completed schedule, best 7.11e12.
3. BKZ-20 (fplll, MPFR) on the width-54 terminal → one stage gave 2.14e12.
4. Escalate from the best checkpoint each round (widths 54→66→78→90, tours 5, nodes 2·10⁶, 3600 s/round, `--basis` = latest `terminal.basis` or tour checkpoint): 1.50e12 → 9.20e11 → 5.37e11 → 3.64e11 → 2.77e11 → 2.07e11.
5. Next round produced `best_phase 181,822,971,283 ≤ cutoff` (exact phase, tour 3, window 350, width 90, rotation 41). The pipeline's `Basis.verify` passed locally and again independently against the original HNF; ingested with `registry.py add`, reviewed `hooiwagen_only`, rebuilt, and queued (§10.1). Organizer submission remains a manual step.

Costs to budget next time: each escalation round is one wall-clock hour at nice 19 on a loaded host; BKZ-20/30/40 partial runs were 900–1700 s caps. Frame quality, not schedule length, was the binding lever after round 2 — escalating tours on a stale frame wastes the hour.

## 11. Auditing certification coverage

### 11.1 Verify that a specific fixture is certified

Use the MariaDB-style query below through Python's sqlite3 module, or attach the database in the `sqlite3` shell:

```sh
python3 - "$SUBMISSIONS/entries.sqlite3" "$SUBMISSIONS/certified-minima.sqlite3" <<'PY'
import sqlite3
import sys

entries, minima = sys.argv[1], sys.argv[2]
with sqlite3.connect(entries) as db:
    db.execute('ATTACH DATABASE ? AS minima', (minima,))
    rows = db.execute("""
        SELECT m.rank, m.conductor, m.seed, m.minimum_q, c.proof_kind
        FROM minima.minima m
        JOIN minima.certificates c ON c.hnf_sha = m.hnf_sha
        WHERE m.rank IN (4, 52)
        ORDER BY m.rank, m.conductor, m.seed
    """).fetchall()
for row in rows[:20]:
    print(row)
print('rows shown:', min(20, len(rows)))
PY
```

For a single fixture, query by `hnf_sha` rather than by rank and seed, because multiple organizer indexes can share a rank.

### 11.2 List observed SVP records without exact certificates

The following query produces a review list of inputs that have at least one SVP Hall observation in the signed registry and no row in the exact-minima database:

```sh
python3 - "$SUBMISSIONS/entries.sqlite3" "$SUBMISSIONS/certified-minima.sqlite3" <<'PY'
import sqlite3
import sys

entries, minima = sys.argv[1], sys.argv[2]
with sqlite3.connect(entries) as db:
    db.execute('ATTACH DATABASE ? AS proofs', (minima,))
    rows = db.execute("""
        SELECT DISTINCT i.hnf_sha, i.rank, i.index, i.seed
        FROM inputs i
        JOIN entries e ON e.hnf_sha = i.hnf_sha
        JOIN routed_entries r ON r.entry_id = e.id
        LEFT JOIN proofs.minima m ON m.hnf_sha = i.hnf_sha
        WHERE r.hall = 'SVP' AND m.hnf_sha IS NULL
        ORDER BY i.rank, i.index, i.seed
    """).fetchall()
print('observed SVP inputs without an exact certificate:', len(rows))
for row in rows[:20]:
    print(*row)
PY
```

At the time this manual was written, the minima index verified 416 fixtures and the query above returned 405 observed SVP inputs without an exact certificate. That is an audit list, not 405 verified failures or 405 claims that all must immediately be certified. Use it to separate three cases:

- **claimed exact minimum without a certificate**: fix the certificate record before publishing the claim;
- **short vector that is not claimed as exact**: label it as a bounded-search qualifier or candidate;
- **full-input exact claim with a missing asset**: restore the proof source and run `verify-minima` before using it.

Do not convert a finite search miss into an exact minimum. Only a supported complete proof changes the status.

## 12. Troubleshooting

### The runner exits with status 1

Inspect `result.json`. If the hall has `outcome: completed finite schedule` and `qualifier: null`, the run answered "no vector found in this finite schedule", not "Hooiwagen crashed". Run with `--progress` to see completed stages and consider a larger width list, more tours, a larger node limit, or a longer wall budget. If you were running only the SVP hall on an unattainable input, status 1 is expected because there is no possible SVP qualifier.

### Output directory already exists

`benchmark.py` deliberately creates a new directory. Use a fresh name, or move the old receipt aside. Do not delete evidence before saving its `result.json` and any proof files.

### Compiler not found

The runner invokes `c++` unless `--compiler` is given. Check that a C++17 compiler is installed and on `PATH`. For a missing compiler on macOS, install the Xcode command-line tools. For Linux, install `build-essential`.

### Missing Python module

If importing `numpy` or `flint` fails, activate the virtual environment used for installation. `python-flint` provides the `flint` module; the distribution name and import name differ.

### Input hash mismatch

`--expect-sha256` compares the SHA-256 of the uncompressed HNF bytes. A digest of the `.gz` file is the wrong value. Decompress with Python or `gzip -dc` and hash that output.

### `Could not isolate the organizer's SVP cutoff`

This message appears when the rank is odd and the organizer SVP cutoff cannot be isolated by the even-rank Gaussian formula. Do not guess a cutoff or force a nearby even rank. Use a hall/input whose cutoff can be computed from the published rule and the exact determinant.

### Arithmetic guard during preparation or search

The native integer calculation left its checked range. If it happens in preparation, try `--wide-rows`. If it happens in the search frame, try `--wide-search`. Use a separate output directory and record the flags in the receipt. If a run stopped after a complete tour, look for a saved `guard_checkpoint` in the receipt and continue with `--basis` only after checking its provenance and digest.

### Wall limit during search

Check `budget_seconds`, the last completed stages, and whether the result is still a usable partial observation. You may increase `--seconds` on a fresh run or resume with a checked basis. Do not report a wall-limited run as a completed schedule.

### `Saved precision stage failed auxiliary HNF membership` with `--tower-order`

Fixed 23 Dec 2026 (§8.5): the permutation must apply during preparation only, with worker rows unpermuted before `lift()`. Update the checkout rather than permuting inputs by hand. Tower order also has no effect with `--basis` (no preparation runs) and is rejected with `--resume-precision`.

### BKZ output file is empty after external `timeout`

fplll only writes its basis at the end (or at its internal `-bkzmaxtime`). If an outer `timeout`/`nice` kill lands first, the file is 0 bytes. Set `-bkzmaxtime` well inside the outer timeout (e.g. 900 s inside 1700 s) so the partial basis flushes. Also use `-f mpfr -p 256`: `-f dd` is uncompiled for BKZ and `-f double` can abort (`infinite loop in babai`) on large frames (§8.6).

### GitHub rejects a push mentioning `entries.sqlite3`

The registry database exceeded GitHub's 100 MB limit in Dec 2026. Do not force it: unstage `entries.sqlite3`, commit the vector/evidence/review/report files, and note the database is regenerable via `registry.py rebuild` (§10.1). Ask before introducing Git LFS — it changes clone behavior for every operator.

### `registry.py verify-minima` fails

Read the first error message. Common causes are:

- a proof asset path that is outside the manifest or repository;
- a source digest in `sources.json` that does not match the archived file;
- a manifest witness or shell that differs from the archived native receipt;
- a proof kind not supported by the verifier;
- an incomplete closed ball or a shell whose grade counts do not match;
- a minimum database left stale by editing `minima.jsonl` without rebuilding.

Run `rebuild-minima` after fixing the manifest; verify all counts and source links before retrying.

### `registry.py rebuild` or a watch process is busy

Generated reports can be rewritten by background watchers. Before committing or running a heavy rebuild, check for active watcher processes and coordinate with their owners. Never edit SQLite files concurrently with a rebuild. `summary`, `verify-minima`, and the read-only Python query above are safe when no rebuild is in progress.

### A background watcher keeps changing files

Some worktrees run `registry.py watch` or periodic refreshes. Their generated CSV, SQLite, ZIP, and report files can change without a code edit. If you are reviewing a documentation change, inspect `git status` and stage only the files you meant to change instead of assuming the whole working tree is yours.

## 13. Reporting and publication checklist

Before publishing a claim from a run, check all of the following:

1. The input identity in the receipt matches the pinned uncompressed HNF SHA-256.
2. The hall target band is the organizer band you intended, using `organizer_svp_q_max` and `organizer_approx_q_max` from the same receipt.
3. A claimed Hall qualifier appears under `qualifier` for that hall, or is explicitly described as an outside-band candidate.
4. A claimed exact minimum appears in `certified-minima/minima.jsonl`, has a valid certificate ID, and passes `verify-minima`.
5. An exact minimum above the SVP cutoff is described with the cutoff, the gap, and the sentence that no vector on the input can qualify for SVP.
6. A finite search that returned nothing is described as a finite search, not as a lower bound or exact minimum.
7. Timings state whether they are CPU or wall time, include what was timed, and identify cold versus supplied basis and platform differences.
8. Any summary that mixes multiple inputs preserves their individual certificate links and rank/index/seed identities.
9. A queued Hall candidate (in `registry.py queue`) is described as queued, not accepted, until `record-status` has an organizer receipt. Vacancy fills state the cutoff and the verified `q` together (e.g. §10.4).

## Appendix A: Useful one-liners

### Hash an uncompressed HNF

```sh
python3 - file.hnf.gz <<'PY'
from gzip import open as gzopen
import hashlib
import sys

print(hashlib.sha256(gzopen(sys.argv[1], 'rb').read()).hexdigest())
PY
```

### Print only qualifier norms from a receipt

```sh
python3 - /tmp/hooiwagen-demo/result.json <<'PY'
import json
import sys

r = json.load(open(sys.argv[1]))
for name, hall in sorted(r.get('halls', {}).items()):
    q = hall.get('qualifier')
    print(name, hall.get('outcome'), q['q'] if q else None)
PY
```

### Verify the exact-minima database

```sh
cd "$SUBMISSIONS"
python3 registry.py verify-minima
```

### Rebuild only the exact-minima database

```sh
cd "$SUBMISSIONS"
python3 registry.py rebuild-minima
python3 registry.py verify-minima
```

### Inspect all four cutoff examples

```sh
python3 - "$SUBMISSIONS/certified-minima.sqlite3" <<'PY'
import sqlite3
import sys

with sqlite3.connect(sys.argv[1]) as db:
    for row in db.execute("""
        SELECT m.rank, m.conductor, m.seed, m.minimum_q, c.proof_kind
        FROM minima m JOIN certificates c ON c.hnf_sha = m.hnf_sha
        WHERE (m.rank = 4 AND m.conductor IN (8) AND m.seed IN (2, 3))
           OR (m.rank = 52 AND ((m.conductor = 53 AND m.seed = 12)
                             OR (m.conductor = 106 AND m.seed = 13)))
        ORDER BY m.rank, m.conductor, m.seed
    """):
        print(*row)
PY
```

The four rows should give:

| Rank | Index | Seed | Certified minimum q | SVP cutoff q | Gap q | Proof kind |
|---:|---:|---:|---:|---:|---:|---|
| 4 | 8 | 2 | 827621 | 395116 | 432505 | `rank_four_rotation_basis` |
| 4 | 8 | 3 | 778933 | 382798 | 396135 | `rank_four_rotation_basis` |
| 52 | 53 | 12 | 4000251 | 3882024 | 118227 | `archived_closed_ball` |
| 52 | 106 | 13 | 3881351 | 3801846 | 79505 | `archived_closed_ball` |

## Appendix B: Glossary

- **Approx-SVP cutoff**: the upper boundary of the Approx-SVP Hall band, computed from the rank and determinant. `Basis.cutoff` holds this value.
- **certified minimum**: the least nonzero squared norm over the full original HNF, backed by a complete proof in `certified-minima`.
- **cold HNF basis**: a starting frame produced by Hooiwagen preparation directly from the original organizer HNF.
- **exact squared norm**: the sum of squares of the integer vector coordinates in physical coordinates.
- **full original HNF**: the literal organizer input matrix, not a reduced, projected, or transformed basis.
- **HNF**: Hermite normal form, the organizer's integer matrix representation used to define the lattice.
- **qualifier**: a verified nonzero vector whose squared norm falls in the requested Hall band.
- **signed shell**: all signed shortest nonzero vectors in the lattice for a certified minimum.
- **SVP cutoff**: the organizer's upper boundary for SVP admission, computed from the rank and determinant. The receipt field is `organizer_svp_q_max`.
- **witness**: one signed vector attaining the certified minimum. A witness by itself does not prove minimality.
