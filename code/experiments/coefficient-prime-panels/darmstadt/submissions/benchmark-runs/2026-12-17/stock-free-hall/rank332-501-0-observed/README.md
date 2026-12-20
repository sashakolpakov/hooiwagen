# Rank 332, conductor 501, organizer seed 0

The width-56 Hooiwagen worker completed four bounded tours and retained an
Approx-SVP witness of squared length **84,959,992,689**. The organizer
cutoff is **115,561,447,123**, and the SVP cutoff is **22,944,134**.
The selected word is row 194 of an exact 249-row coefficient frame,
zero-padded to 332 coordinates. Its first organizer HNF coefficient is
38,813. The literal HNF and each basis row pass modular membership, and
the basis determinant has absolute value equal to the organizer modulus.

| Recorded stage | CPU seconds | Elapsed seconds |
|---|---:|---:|
| First qualifying observation, squared length 108,275,740,090 | 18.5217 | 47.9336 |
| Selected observation, tour 4/window 146 | 70.2895 | 167.311 |
| Complete observed width-56 worker | 75.918474 | 181.068935 |
| Final width-56 stage including verification | 76.160920 | 181.479419 |
| Selected acquisition chain including preparation | 623.853324 | 1445.968206 |

Observer elapsed starts after the input frame is loaded. The acquisition
total sums the recorded stage clocks. The trace reports 51,148 physical
observations. The verifier replays the 17 signed improvements recorded
in the trace and checks that the selected frame contains its best
Approx-SVP word.

Run using Python and python-flint.

```sh
python3 ../replay_observed.py .
```

`provenance.json` pins the original organizer archive member and
lists the hashes and clock records of the preparation chain.
The replay reads the HNF, selected basis, and signed worker receipt from the existing registry paths.
