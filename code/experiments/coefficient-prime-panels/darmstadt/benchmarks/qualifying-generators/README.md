# Qualifying generators on both rank-512 organizer inputs

The following pairs consist entirely of qualifying Approx-SVP words. In each case the two 512-element rotation sets generate the full original ideal as an integer lattice.

| Seed | Squared cutoff | Squared norms of generating pair | Principal-index bit lengths | Coprime pairs in the archived qualifying set |
|---|---:|---|---|---|
| 0 | 274,772,303,847 | 241,891,857,396 and 250,153,616,007 | 4,363 and 4,336 | 20 of 21 |
| 1 | 274,583,112,094 | 227,078,884,453 and 254,565,809,333 | 4,325 and 4,362 | 9 of 10 |

In the ring $R=\mathbb Z[X]/(X^{512}+1)$, the index of a nonzero principal ideal $xR$ in the organizer ideal $I$ is $|N(x)|/P$, since evaluation has index $P$. The index of $xR+yR$ in $I$ divides both principal indices. A gcd of one certifies generation. Multiplication by $X$ preserves coefficient length. An integer basis selected entirely from those qualifying rotations remains open.

Run `python3 verify.py` from this directory. The standard-library reader reconstructs both entire HNFs, including footers, to their organizer SHA-256. It rechecks all twelve signed words, both strict squared cutoffs, norm indices by successive quadratic relative norms, every gcd, and all 41 logged 112-row intermediate sieve outputs in the three included arms. An independent resultant calculation on the development archive agreed on every absolute norm. The retained pair corpus comprises the qualifying signed files from the long-wave sieve, focus224 and warm112 runs. Neither input requires a primality assumption for this verification.

| Input and frame | Best intermediate squared norm | Winning native CPU interval | Complete native sieve CPU |
|---|---:|---:|---:|
| Seed 0, ordinary | 258,753,225,801 | 47.01–64.12 s | 79.50 s |
| Seed 0, same 112 rows, folded metric | 241,891,857,396 | 64.35–78.26 s | 78.29 s |
| Seed 1, first 112 of the 224-row transformed frame | 227,078,884,453 | 39.75–52.67 s | 66.58 s |

Both seed-zero arms share 960 CPU seconds for the initial full basis and 988.75 CPU seconds of further full-basis conditioning. The measured folded and ordinary terminal minima were both 292,958,987,363. On the seed-one run the original input basis cost 960 CPU seconds, subsequent full-basis conditioning 825.53, and preparing the 224-row basis a further 48.57. The final native schedule used 66.58 CPU seconds. On the original unchanged 112-row seed-one control a 120-CPU-second stock run gave 268,962,056,661. These are different benchmark arms. Only the two seed-zero rows in the table are a same-frame metric comparison.

The included files replay the supplied outputs and the native logs. Recorded terminal statistics, historical preparation clocks and acquisition of the earlier words are upstream measurements. Reproducing those solver timings requires the original acquisition software and frames. The verified words and spanning proof require only the small local files. [Verification output](verified.json) · [Stand-alone checker](verify.py)
