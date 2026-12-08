# A stronger ordinary baseline on the frozen degree-64 input

Alexander Kolpakov

The single exact Gram-LLL run at **delta 99/100 succeeded**: five of its
64 columns have squared energy four and belong to the archived shortest
shell. The subsequent 4032 signed column pairs have minimum five and add no
shortest vector. This is a separately frozen, **post hoc stronger baseline**;
it does not replace or relabel the earlier delta-3/4 blind miss.

Only `../input.json`, with schema `id,G,J`, was supplied to selection. The
algorithm used `G` and no scalar rotations or orbit corrections. The local
copy `gram_lll.py` retains the descending size reduction, half-up rounding,
strict Lovasz swaps and exact rational updates of
`experiments/deterministic_gram_lll.py`, with delta passed explicitly.
The original helper is unchanged. `freeze.json` hashes the input, protocol,
worker, runner, local copy and all six transitive repository helper sources,
as well as the original reference implementation.

| Stage | Proposals | Least energy | Proposals at that energy | Shortest vectors found | Seconds |
|---|---:|---:|---:|---:|---:|
| Reduced columns | 64 | 4 | 5 | 5 | 0.0274 |
| Raw signed column pairs | 4032 | 5 | 1 | 0 | 2.2201 |

The complete menu contains 4096 proposals; 4091 are not shortest vectors.
No deduplication, rotation closure, correction menu or additional search was
performed. Every proposal was repriced exactly in the original Gram matrix.
The distinguished output is the first least-energy proposal in the frozen
order; all five minimum proposals and their public integer coordinates are
retained.

The full attempt took **21.9286 seconds** from process launch through reap,
against the frozen 60-second deadline, with no timeout or retry. Setup took
0.0228 seconds, initial exact LDL 1.3431 seconds, reduction 17.3531 seconds,
and final exact basis checks 0.8868 seconds. The reduction made 35,245 loop
iterations, 17,609 swaps and 111,850 nonzero size reductions. These are local
finite measurements, not a complexity bound.

The returned basis transformation `U` has determinant -1. The worker
recomputed `U^t G U`, its complete exact Gram-Schmidt data, all size-reduction
conditions and all Lovasz inequalities at delta 99/100. It checked the energy
of every raw proposal in `G`. `worker-result.json` and the nested worker
record in `result.json` include `U`, the reduced Gram, stage histograms,
winning coordinates, timing and work counts.

`result.json` was saved before reference evaluation and had SHA-256

    f406a81c95fc990730373c37ec809610de1fbe352ecca68fcd154124d63bd8b3

Only then was `../verification-only.json` opened. `evaluation.json` records
the frozen result hash and exact membership of the five selected words in
the 256-word reference shell. The archival completeness proof supplies the
lower bound; this baseline found and verified shortest words but did not
independently enumerate the entire ambient ball.

`attempt.json` records the unique attempt. `run_once.py` refuses a second
attempt when that ledger exists. `manifest.json` and `SHA256SUMS` record the
final artifact bytes. No BKZ, SVP oracle, generic ball enumeration or further
experiment was run, and no publication file was changed.
