# Stock proved closest-vector comparison on the first 64 head targets

Two official Darmstadt rank-512 inputs supply 64 translates apiece of an integral 48-row lattice in 512 physical coefficient coordinates. At the previously attained squared norms, the reversed-dual head search excluded every translate. Stock fplll 5.5.0 proved closest-vector search completed 18 and 20 of the same queries under separate 35-CPU-second budgets. Every completed distance exceeded the corresponding cutoff.

| Official seed | Squared cutoff | Stock proved returns | Lowest returned squared distance | Stock CPU to stop | Stock wall including readback | Reversed-dual cutoff decisions / wall |
|---|---:|---:|---:|---:|---:|---|
| 0 | 489,983,142,723 | 18/64 | 881,243,423,268 | 34.999 s | 44.038 s | 64/64 · 1.513 s |
| 1 | 575,923,014,045 | 20/64 | 974,575,794,497 | 35.011 s | 40.469 s | 64/64 · 1.427 s |

The comparison concerns the common decision of whether an integer head correction reaches the inclusive cutoff. For each completed query stock CVP also supplies one closest vector and its exact distance above the cutoff. The decision solver made no claim to that additional output. The trials used no pooled targets or shell multiplicity measurements. [Matched head experiment](../head-timing/README.md)

## Inputs and trial

In the original 160-row basis, take the first 48 rows as the head B. For each of the 64 ordered labels v in the first64 bank, form the literal target −y, where y is v times the remaining 112 rows. One stock LLL reduction per fixture gives B′ = UB. The upstream proved backend returns reduced-basis coordinates c. Restoring the signed word gives y+cB′ in the original ideal. The harness stops on the first qualifying vector, exhaustion of the 64 targets, or the guard. The cutoff file-order indices interrupted were 18 and 20, counting from zero; 45 and 43 further queries had yet to start.

The source-only harness calls the public GMP-integer routine with the CVPM_PROVED method and default flags. The stock LLL parameters were .995 and .505. For both actual inputs the verifier checks the required .99/.51 size and Lovász inequalities by exact fraction-free Gram elimination. The upstream fpylll proved wrapper selects the same native routine. [fplll 5.5.0 method contract](https://github.com/fplll/fplll/blob/5.5.0/fplll/svpcvp.h) · [fpylll solver call](https://github.com/fplll/fpylll/blob/master/src/fpylll/fplll/svpcvp.pyx)

| Historical component in seconds | Seed 0 CPU / wall | Seed 1 CPU / wall |
|---|---:|---:|
| Organizer and target formation | 0.787 / 1.077 | 0.793 / 0.922 |
| Stock LLL | 0.019 / 0.020 | 0.016 / 0.022 |
| Completed closest-vector calls | 33.010 / 41.466 | 33.796 / 38.978 |
| Entire native process, including the interrupted call | 34.212 / 42.890 | 34.219 / 39.471 |
| Total through stop | 34.999 / 43.967 | 35.011 / 40.392 |
| Subsequent independent integer readback, CPU | 0.069 | 0.072 |

LLL and completed closest-vector times are included in the native process row. The CPU timer was delivered about 11 ms beyond the nominal combined allowance on seed one. Upstream frame and label acquisition and compilation were outside both trial clocks. All 38 signed vectors, reduced and original coefficients, historical timing fields, backend binary/library hashes and process statuses are in [the archived reports](results.json.gz). [Seed-zero native transcript](public-0.log) · [Seed-one native transcript](public-1.log)

## Offline verification

Use Python 3.10 or newer, with this directory beside the published head-timing and prefix-codes directories. Run from this directory.

```sh
python3 -B verify.py
```

For another layout, pass `--head-timing PATH --prefix-codes PATH`. The verifier reads the shared examples.json.gz, fixtures.json and two frame files; the frames are stored once. It authenticates the two organizer HNF byte hashes from the supplied modular data, checks every basis membership, rebuilds every target and matches the original solver job byte hash. It parses the stock transcripts, verifies the LLL transform is unimodular, checks the LLL inequalities, reconstructs all completed words by two coefficient routes, and recomputes each squared distance and HNF remainder. It verifies the CPU-guard accounting from the preserved reports and final started-target lines. The historical closest-vector guarantee is supplied by the successful proved-backend calls. The arithmetic readback itself does not enumerate those 38 closest-point balls. [Expected replay output](replay.log)

## Fresh stock invocation

Build against fplll 5.5.0, GMP and MPFR with a C++17 compiler and pkg-config. On a POSIX system the runner budgets 35 CPU seconds including current target formation, with a secondary 120-second wall limit. Run the fixtures in sequence. Each new log records all completed calls and the last started target. The portable runner uses Python integer arithmetic for setup; the archived setup used NumPy and python-flint. Scheduler load, compiler, library build and setup cost can change how many targets finish.

```sh
c++ -O2 -std=c++17 public.cpp $(pkg-config --cflags --libs fplll gmp mpfr) -o public
python3 -B run.py 0 > trial-0.log
python3 -B run.py 1 > trial-1.log
```

To inspect or run the exact native job without the timing wrapper, emit the byte-for-byte original input using `python3 -B verify.py --emit-input 0` or `--emit-input 1`. The original source hash for public.cpp is 782ebe42dbf7072928e89bd5d8a0868f8ab6444987492ad577f084a9d5fd4b87. [Source](public.cpp) · [Bundle hashes](SHA256SUMS)
