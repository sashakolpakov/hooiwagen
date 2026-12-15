# PARI complete-shell comparison at rank 64

The official rank-64, conductor-128, seed-zero ideal has 128 signed words at squared minimum 4,906,283. This experiment asks PARI/GP for the coordinates of the nonzero closed ball through that grade. It starts from the 64 original-coordinate rows in the shared reduced-basis certificate. Before launching GP, the driver checks all 64 rows against the official HNF, verifies their determinant, and constructs the integral Gram matrix. [Common basis](../rank64.json) · [Official challenge](https://www.latticechallenge.org/ideallattice-challenge/) · [Complete reference vectors](../shortest-vectors.json.gz)

PARI receives the Gram entries as 256-bit binary reals after an exact round-trip check of every entry. Its Fincke–Pohst call is `qfminim(G,4906283.5,512,2)`. Integer squared lengths make the half-unit allowance safe at the boundary. The stock of 512 sign pairs exceeds the known 64 pairs. When PARI returns, the driver applies every coefficient vector to the shared basis, adds the opposite sign, checks the original congruences and squared lengths, and compares the entire coordinate set to the exact reference shell. PARI releases the coordinate matrix on return. [Driver](pari64.py) · [PARI qfminim documentation](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Linear_algebra__Vectors__matrices_and_sets.html#qfminim)

The process clock includes launching GP, reading its script, its internal reductions, and the complete search or timeout. The end-to-end clock also includes local input validation and output checking. Both clocks start after the shared basis has been prepared. The exact reference run on this input certified all 128 words in 179.16 s wall and 123.38 s CPU, including profile fitting and checks. Timings come from separate runs. [Matched methods and timing boundaries](../README.md#rank-64) · [PARI measurement](pari64.json)

On macOS arm64, PARI/GP 2.17.4 entered the vector enumeration and reached its 1,800 s wall limit. It used **1,800.21 s process wall and 117.79 s process CPU**, with 1,801.35 s end to end. The count and coordinate matrix were still pending when the process stopped. This wall-limited trial received less CPU time than the exact reference run on this busy host. [Measurement and diagnostic stages](pari64.json)

A separate cold restart gave GP a **150 s process CPU limit** and a 3,600 s wall ceiling. It used **150.65 s CPU and 1,216.38 s wall**, with 1,216.77 s end to end. It reached the CPU limit in Fincke–Pohst enumeration before returning a count or coordinate matrix. The operating system enforced the CPU limit. Its wait4 usage includes both user and system time. Across both independent starts, GP used 268.44 s CPU. [Both PARI receipts](pari64.json)

## Reproduce

Install PARI/GP and the Python package `python-flint`. Give the driver the extracted official seed-zero HNF and a new output directory. It preserves the generated GP script, event log, output and diagnostic streams, and checked result.

```sh
python3 pari64.py /path/to/ideallatticedim64index128seed0.txt /tmp/pari64-run --seconds 1800
python3 pari64.py /path/to/ideallatticedim64index128seed0.txt /tmp/pari64-cpu-run --seconds 3600 --cpu-seconds 150
```
