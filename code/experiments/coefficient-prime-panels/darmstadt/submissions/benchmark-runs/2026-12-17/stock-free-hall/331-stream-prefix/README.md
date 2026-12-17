# Rank 330, conductor 331, organizer seed 0

The stock-free width-56 continuation fills the Approx-SVP vacancy. The
selected word has squared length **47,586,912,942** against an organizer
cutoff of **114,013,652,071** and SVP cutoff of **22,776,493**. Its
literal HNF SHA-256 is
`a28deb6478dabf9d64a4d785e2ecdb1ee6678723e05cb5b65d54b4da57c3843c`.
The word is row 225 of the retained 260-coordinate incumbent frame,
zero-padded to 330 coordinates. Its first HNF coefficient is 30,925.

| Stage | Best squared length | Stage CPU seconds | Stage elapsed seconds |
|---|---:|---:|---:|
| Exact streamed d260 preparation and phase | 69,074,442,262,711,181 | 364.799 | 983.391 |
| Deep integral conditioning | 3,158,803,431,756,689 | 25.445 | 58.480 |
| Width 30 | 1,005,087,663,008 | 19.327 | 44.260 |
| Width 42 | 321,408,525,710 | 8.645 | 19.151 |
| Width 48 | 116,053,708,150 | 22.261 | 51.056 |
| Width 56 and verification with terminal phase readout | 47,586,912,942 | 93.548 | 218.975 |

The selected dependency chain totals 534.025 CPU seconds and 1375.315
summed stage elapsed seconds. The width-56 native worker alone took
79.510 CPU seconds and 188.540 elapsed seconds. It emitted the first
qualifier, `q=109996761012`, on the first insertion, after 0.141278
process CPU seconds and 0.041746 observer elapsed seconds. The observer
wall clock starts after the input basis is loaded. Native evaluation
retained the eventual winning observation at tour five, window 173.
The terminal phase bank attained `q=54173114749`. Retaining the
intermediate physical word shortened the squared length by 12.16% on
the same reduction trajectory.

The exact streamed reducer emitted dimensions 236, 248 and 260 at
344.086, 344.725 and 345.355 native CPU seconds. All three signed
frames have exact determinant of absolute value equal to the prime
modulus and each row lies in the original HNF. The d260 stream
checkpoint equals the terminal native preparation output byte for
byte. Geometry using `pi > 157/50` certifies squared ceilings
14,879,181,653, 6,113,767,924 and 2,733,133,944 respectively. Its first
support certificate for one tenth of the organizer cutoff is d240.
The d236 extra phase probe cost 17.576 CPU seconds outside the
selected acquisition chain. Compilation, exploratory control
work and final archival replay are separately scoped.

The loadable signed acquisition record is
`../331-0-b56-observed-d260.json` with an adjacent exact basis. The
parent hashes identify the streamed frame and the intervening
conditioning. `b56/trace.log.gz` retains the native observations,
arithmetic-width parameters and shell clocks. `b56/checked.json.gz`
independently checks the full dependency chain, both cutoffs, every
logged signed word and the terminal outcome. `preparation-checked.json`
pins the original organizer ZIP and each streamed checkpoint.

To replay the width-56 observer, build from this directory with
`c++ -O3 -std=c++17 -I .. observed_tours.cpp -o /tmp/hooiwagen-observed-tours`.
Prepend `b56/descriptor-header.txt` to the uncompressed B48 basis named
by the selected acquisition's parent receipt. The descriptor digest is
recorded in `b56/SHA256INPUTS`. Pass a temporary snapshot path as the
sole argument to the observer. Exact HNF and determinant checks apply to
both the selected snapshot and the terminal frame.
