# One post hoc exact Gram-LLL baseline at delta 99/100

Alexander Kolpakov

This is one exploratory stronger ordinary baseline on the previously packaged
degree-64 input. It does not replace the earlier delta-3/4 blind experiment.
Freeze this file, all executable sources, all transitive repository helper
sources and the public input before the single attempt.

The worker reads only `../input.json`, whose exact schema is `id,G,J`.
Its algorithm uses `G`; `J` is not used to expand or correct its proposals.
Do not read `../verification-only.json` during selection. Save the complete
result or timeout record before any reference comparison.

Copy `experiments/deterministic_gram_lll.py` locally, retaining its exact
rational Gram-Schmidt updates, descending-column size reduction, half-up
rounding and swaps on strict Lovasz violations. Change only the explicit
delta parameter to `Fraction(99,100)` and add stage/work accounting. Leave
the original source unchanged. Validate the final unimodular transformation,
the exact Gram-Schmidt identity, full size reduction and every Lovasz
condition at the prescribed delta.

For a completed reduced column basis `U`, enumerate this raw menu, in order:

1. The 64 columns, in written order.
2. For `0 <= i < j < 64`, in lexicographic pair order, `U_i+U_j` followed by
   `U_i-U_j`.

There are exactly `64+2*binom(64,2)=4096` proposals, including 4032 pairs.
Do not add scalar rotations, orbit corrections, further reduction, BKZ,
random restarts, auxiliary sublattices, or changed parameters. Score every
proposal exactly in the original `G`. Retain all ties at the best energy,
with the first proposal supplying the distinguished witness. Record column
and pair stages separately, including unsuccessful proposals.

Allow exactly one worker process, with a 60-second wall-clock limit starting
immediately before subprocess launch. Process startup, imports, input
validation, exact reduction, exact basis checks, menu construction, repricing
and output writing all count. Kill and reap the process at the limit. Do not
retry on a timeout or error. A timeout is not a completed reduction or a
winner; retain the last stage checkpoint and partial work counts only.

On success save `U`, the reduced Gram, exact minima of both menu stages,
winning public coordinates, histograms, stage times, reduction counters,
software versions and hashes. Independently check all required exact
identities within the worker. No SVP or general enumeration is called.

The runner first writes `result.json`. Only a separate later evaluation may
open the verification artifact and compare the frozen selected words with
the archived complete shell. Hash `result.json` before doing so and record
that hash in `evaluation.json`. Preserve failures and the single-attempt
ledger. No manuscript or published release is changed.
