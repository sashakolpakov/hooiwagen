# Checkpointed BKZ on the native working sections

These trials ask how much ordinary fplll BKZ can shorten a word once the native method has supplied a working section. All grades are squared Euclidean lengths in the original seed-zero coefficient ideal. The measured search begins at the archived Gaussian basis. The exact replay authenticates the official HNF and verifies all successful row transformations.

| Ambient rank | Real section rank | Input best | Returned best | Squared-grade gain | Solver CPU | Elapsed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 384 | 71,152,687,736,775,501 | 54,292,729,031,010,429 | 1.31× | 40.08 s | 398.93 s |
| 512 | 256 | 1,520,618,229,372,210,381 | 694,352,833,198,010,651 | 2.19× | 37.61 s | 276.58 s |
| 1024 | 256 | 392,291,577,333,006,234,879,359,244,484,157,652,366,970 | 134,071,939,096,433,328,037,221,303,692,784,195,216,965 | 2.93× | 52.88 s | 532.79 s |

The three trials used one thread per fplll process on a shared host. The two rank-512 trials shared a single twelve-minute wall allowance, including failed startup checks. The rank-1024 trial had its own twelve-minute allowance. Each case record includes the returned physical word, each attempted window, exact input hashes, timings, and every timeout. Section acquisition has a separate cost. The measured driver pinned the original HNF bytes by SHA-256. The public replay also checks the entries of every HNF row. [Measurement](native-bkz-results.json)

The matched real-rank-256 trials used identical BKZ-24 single-tour parameters on their first seven 64-row windows. All eleven such windows completed on the larger real-rank-384 section. A full BKZ-24 tour timed out at 350 seconds on both initial trials. The remaining rank-512 time went to the matched rank-256 control. The remaining rank-1024 time went to three 128-row windows. Board qualification requires an original squared grade at most 274,772,303,847 or 1,098,602,858,018 respectively. Both unrestricted minima remain open.

For each Gaussian row with real and imaginary parts $(a,b)$, the integer section includes both $(a,b)$ and $(-b,a)$. Removing identically zero columns preserves lengths. Each recorded transformation has determinant $\pm1$ and applies only to the indicated consecutive rows. The verifier checks the original evaluation congruence and squared length after every accepted change. The package includes the checkpoints, so exact verification needs python-flint and the official input, without rerunning BKZ. [Verifier and search driver](native_bkz.py) · [Saved transformations](native-bkz-transforms.json.gz)

From this directory, run

    python3 native_bkz.py 512 --cache /tmp/darmstadt-hnf
    python3 native_bkz.py 512 --section 256 --cache /tmp/darmstadt-hnf
    python3 native_bkz.py 1024 --cache /tmp/darmstadt-hnf

For a fresh search add the option ‘--run’ with a new output directory. The measured backend was fplll 5.5.0. A machine that completes a previously timed-out window can produce a different chain of later transformations.
