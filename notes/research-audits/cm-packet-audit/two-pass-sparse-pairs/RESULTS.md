# Exact checks of short matched pairs for two shear passes

All six predeclared tests produced independent short pairs beyond the required rank threshold. In ordinary dimension 256 the ranks were **236, 220 and 219**, all above 128. In dimension 512 the ranks were **472, 375 and 377**, all above 256. Every pair came from a zero incidence column or two parallel signed incidence columns. No longer graph circuit was needed on these dimensions. [Pre-outcome protocol](PROTOCOL.md) · [Exact counts, ranks and matrix hashes](../../../../code/research-audits/cm-packet-audit/two-pass-sparse-pairs/results.json)

| Dimension and case | Port counts, A and B | Maximum forest depths | Zero / two-column relations | Rank of both images | Maximum one-norms of t, At, Bt | Seconds |
|---|---|---|---|---:|---|---:|
| 256, opposing chains | 5 / 5 | 255 / 255 | 0 / 236 | 236 | 2 / 30 / 33 | 1.14 |
| 256, seed …601 | 4 / 4 | 191 / 192 | 0 / 220 | 220 | 2 / 46 / 44 | 1.14 |
| 256, seed …602 | 4 / 4 | 192 / 191 | 0 / 219 | 219 | 2 / 43 / 47 | 1.15 |
| 512, opposing chains | 10 / 10 | 511 / 511 | 0 / 472 | 472 | 2 / 35 / 65 | 2.51 |
| 512, seed …601 | 8 / 8 | 383 / 383 | 2 / 373 | 375 | 2 / 44 / 45 | 2.22 |
| 512, seed …602 | 8 / 8 | 384 / 383 | 0 / 377 | 377 | 2 / 46 / 47 | 2.31 |

The independent implementation constructed $A=S_1$, $B=S_2^{-1}$ and $S_2$ as full integer matrices and checked both inverse identities. With root depth zero and cut period 48, it verified $A=Q_A+A_{\rm ports}R_A$ and the corresponding equality for $B$ entry by entry. In all cases the largest prefix one-norm was 47, below the permitted 49. Each incidence column on either side was zero or a single signed unit. For every recorded $t$, it verified $R_A t=R_B t=0$, both prefix images, the one-norm bounds and $A S_2(Bt)=At$. For $T$, $AT$ and $BT$, rank modulo the prime 65,537 equaled the number of columns. Hence each has that rank over the rationals. Complete integer witness matrices and schedules are stored in the six case-named NPZ files. All 2,304 starting columns and all 1,899 resulting relations were checked. [Source](../../../../code/research-audits/cm-packet-audit/two-pass-sparse-pairs/check.py) · [Manifest](../../../../code/research-audits/cm-packet-audit/two-pass-sparse-pairs/manifest.json)

A finite-dimensional count explains why parallel columns suffice here. If there are $a,b$ ports, at most $a+b+2ab$ distinct nonzero signed column signatures exist up to simultaneous negation. The single-side signatures contribute $a+b$, and each pair of ports has two relative signs. Keeping one representative for each signature and subtracting every other matching column gives $D$ minus the number of signatures independent relations, including the zero-column unit vectors. With $a,b\le\lfloor D/48\rfloor$ this gives ranks at least 196 and 292 for the two tested dimensions, even before examining schedules. The unrestricted-degree proof uses longer signed-graph walks. [Two-pass marked chart theorem](../../../TWO_PASS_MARKED_CHART.md)

These are exact tests of an intermediate linear-algebra construction with known schedules. The blind chart-acquisition and shortest-vector algorithms have separate input and work requirements. The pre-execution manifest SHA-256 is 1af58aa8fe097ec5601577f674534bee92328ffd10425b5826aee023fef0300b.
