# Held-out Hooiwagen observations and exact preparation

The runs start from literal seed-zero organizer HNFs. The exact
preparation uses the project’s fraction-free Gram recurrences.
The later projected tours use floating proposals with integral
row operations. Every returned signed coordinate vector and
complete frame is checked in exact integer arithmetic.
No upstream lattice-reduction or vector-search tool is called.

## Physical outputs during projected tours

| Input | Frozen Approx leader, squared | B52 endpoint | B58 transient squared | B58 terminal with phase readout | B58 stage CPU / elapsed |
|---|---:|---:|---:|---:|---:|
| 204 / 309 / 0 | 129,847,650 | 283,739,202 | 187,054,581 | 212,725,628 | 48.024 / 156.161 s |
| 212 / 321 / 0 | 156,670,457 | 425,285,546 | 266,934,717 | 295,555,821 | 51.415 / 169.571 s |

These B58 schedules use the identical trajectory for each input’s
transient and terminal columns. Observations cover input rows,
rows after initial relaxation, each inserted front row and each
row of the subsequent local relaxation window. The observer
maintains the best physical grade per numerical hall. Terminal
phase scoring applies the existing orbit reader to every final
basis row, which includes signed pairs of rotations of one row.
The transient grade was 12.07% and 9.68% lower, respectively.
Both inputs remain behind their listed Approx leaders. A later
separate rank-204 B64 continuation returned 171,918,601 and also
missed that leader. Its timing is outside this table.

The trace JSON separates the native worker interval from the
stage interval, which includes exact output checks and terminal
phase readout after input authentication. The prep rows
in each `inputs-INDEX.json` link the chain from literal HNF to
the B52 input frame. The trace stage requires already-paid B52
frames. At 204 the selected B52 dependency chain was 152.097 CPU
seconds, and at 212 it was 168.514 CPU seconds. Each original
archive path and literal member hash is in `original-inputs.json`.
No HNF or full basis is duplicated here.

## Exact first-coordinate functional

Write `D_j` for the leading Gram determinant through row j, set
`D_(-1)=1` and write `B[i,j]=D_(j-1)<b_i,b_j*>`. Maintain
`eta[j]=D_(j-1)<e_0,b_j*>` for the fixed physical coordinate
functional. When row i first arrives, its unmodified form is
`c_i e_0+e_i`, and the prior rows span the first i coordinates.
Then `B[i,j]=c_i eta[j]` for j<i and `eta[i]=0`. Size reduction
preserves the Gram–Schmidt vectors. The exact two adjacent-swap
updates of any deferred Gram row also apply to eta. The new
arrival rule produces the identical exact Gram row and decisions.

This replaces `binom(d,3)` exact divisions in first arrivals with
two extra divisions per adjacent swap. On rank 204 the old 206,540
swaps incurred 413,080 added divisions against 1,394,204 removed.
Two hundred paired toy runs gave byte-identical signed bases and
diagnostics. The literal rank-204 pair has the same result, with
basis SHA `bc8467655cfbd40c67e2edf67fddebb40f2a4eca0a47263c8928561ce3a1e98b`.
The original preparation interval was 73.281 CPU seconds, including
fixture lookup/validation. The new worker used 65.454 CPU seconds
and its worker-plus-validation interval used 66.334 CPU seconds,
measured after authenticating the organizer bytes. These recorded
prep clocks have different starts. They give neither a matched
native-only speed percentage nor any speed claim on larger inputs.
Compilation was 1.47 CPU seconds, measured separately.

## Replay

Build with a C++17 compiler, GMP development headers and libraries.
The exact checker and phase routine use python-flint and NumPy.

```sh
c++ -O3 -std=c++17 gram_lazy.cpp -lgmpxx -lgmp -o gram_lazy
c++ -O3 -std=c++17 heldout_eta.cpp -lgmpxx -lgmp -o heldout_eta
c++ -O3 -std=c++17 gram_fast.cpp -o gram_fast
c++ -O3 -std=c++17 gram_tours.cpp -o gram_tours
c++ -O3 -std=c++17 gram_wide.cpp -o gram_wide
c++ -O3 -std=c++17 heldout_trace.cpp -o heldout_trace
python3 replay.py eta /path/to/ideallatticedim204index309seed0.txt
python3 replay.py trace /path/to/ideallatticedim204index309seed0.txt
python3 replay.py trace /path/to/ideallatticedim212index321seed0.txt
```

The trace replay starts at the literal organizer rows unless supplied
a matching archived B52 frame by `--frame`. It checks the supplied
or reproduced frame digest, every physical row, both determinants,
the observed signed word and the terminal grades. Floating proposal
steps can depend on the compiler and architecture. The frozen hashes
test byte-for-byte reproduction on the measured environment.

A short independent checker requires only the original HNF bytes
and the signed receipt.

```sh
python3 replay.py verify /path/to/ideallatticedim204index309seed0.txt
python3 replay.py verify /path/to/ideallatticedim212index321seed0.txt
```

Supply `--frame` and/or `--terminal` with the archived basis files
to verify their hashes, exact determinants and row membership too.
This short mode checks saved output and does not rerun acquisition
or infer the numerical shortest vector. The archived measurement
wrappers `heldout_trace_run.py` and `heldout_eta_run.py` are included
for source attribution; use the standalone `replay.py` above.
