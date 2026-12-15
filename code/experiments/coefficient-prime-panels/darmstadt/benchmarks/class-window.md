# Rank 256 class screen beyond 25 million

This calculation continues the [certified interval through 25 million](../rank256-window-25m.json) for the official conductor-512, seed-zero ideal $I$ of index $P$. For every nonzero original word $x$, the ideal $A=(x)/I$ is integral, and the arithmetic–geometric mean inequality on the conjugates of $x\bar x$ gives $q(x)^{128}\ge P N(A)$. The [earlier proof](../README.md) excludes a purely dyadic cofactor. Below $7681^2$ its odd part can contain only one prime ideal, since the smallest odd prime-ideal norm is 7,681. The screen tests these possible odd norms in increasing order. A rejected odd prime remains excluded after multiplication by any power of the principal dyadic prime.

The full interval $(25,000,000,35,000,000]$ has 2,256 candidate odd prime-ideal norms. All are excluded, giving $N(A)\ge35,000,001$ and **$q(x)\ge1,200,456$**.

The first scan excluded all 1,577 candidates in $(25,000,000,31,965,697]$. One was the square $5119^2$. At the split prime 27,934,721 the degree-32 and degree-16 equations admitted eight and sixteen orientations respectively, with empty intersection. The 2,400.255-second time limit stopped the first scan after the row for 31,965,697. That row gives a squared minimum of at least **1,199,606**. The resumed scan took 1,330.643 seconds, exhausted the remaining 679 candidates, and recorded completion. At its only split-prime join, 33,848,833, the eight and sixteen permitted orientations were again disjoint. Timings are shared-host elapsed times for PARI/GP, including its class-group and primality setup and excluding the earlier certificates.

From the benchmarks directory the commands below use the official extracted challenge file. The first checks the saved labels, every residue degree, the full prime-power inventory, every common orientation, and the integer 128th-root endpoint. The second additionally recomputes the labels with PARI/GP and compares every row. [Verifier](class_window.py) · [Compressed transcripts and timings](class-window-results.json.gz) · [Class identities](../verify.gp)

```sh
python3 -B class_window.py /path/to/ideallatticedim256index512seed0.txt
python3 -B class_window.py /path/to/ideallatticedim256index512seed0.txt --recompute
```
