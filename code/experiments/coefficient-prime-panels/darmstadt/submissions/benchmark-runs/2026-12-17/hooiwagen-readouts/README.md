# Hooiwagen Approx-SVP results, 17 December 2026

The rank-128 run reproduced the existing signed project entry. The rank-196 and rank-198 runs produced two new candidates for vacant Approx-SVP slots in the archived standings. All three words passed verification against their original HNFs. The rank-128 source bank and the other two input bases came from stock reduction. [Dated hall comparison](../../../HALL-DIMENSIONS.csv) · [Exact source routines and SHA-256 digests](source-files.md)

| Rank | Index / seed | Best squared length before Hooiwagen's readout | Returned squared length | Approx display | Public display in snapshot |
|---:|---|---:|---:|---:|---|
| 128 | 256 / 1 | 14,878,266 | [13,293,838](../../../vectors/256-1/13293838-c5d190043d36e896.txt) | 3,646 | 3,652 |
| 196 | 197 / 0 | 937,142,282 | [923,913,871](../../../vectors/197-0/923913871-794119b09041c612.txt) | 30,396 | Vacant |
| 198 | 199 / 0 | 988,581,080 | [986,526,596](../../../vectors/199-0/986526596-1ad8649a170aa032.txt) | 31,409 | Vacant |

## Rank 128

On the same 65,536-entry bank, uncorrected pairs and stock both returned 14,878,266. Hooiwagen's signed-pair readout with a 40-coordinate correction reproduced every coordinate of the previously archived word. The replay recovered the same 6,062 shortlisted addresses up to ordering, and the exact check visited 3,590,075 nodes across them. Alexander Kolpakov's published entry on this input had squared length 13,336,302 in the 13:42 UTC snapshot. [Replay receipt](verified.json) · [Reacquired signed output](ordinary-final/pairs/1/exact-words.json) · [Earlier signed receipt](../../../evidence/e24d35c960ad532aef10c201f875fd5f9e33c0b305946937e19bfecc81d6a37e.gz)

The correction took 36.00 GPU seconds on the Apple M5. The complete warm replay took 56.69 seconds elapsed and included the direct-pair comparison and exact verification. The supplied frame had cost 23.73 BKZ CPU seconds. Producing the stock bank on that frame had cost another 150.56 CPU seconds. [Timing receipt](verified.json)

## Ranks 196 and 198

Hooiwagen's orbit readout scored every row of each prepared basis. On the winning BKZ-36 bases it selected a rotation by 182 positions of row 99 at rank 196 and by 42 positions of row 21 at rank 198. Row numbers start at zero. The original basis minima already qualified for the vacant slots. The reduction in squared length measures the additional effect of the Hooiwagen step. [Rank-196 acquisition receipt](../../../evidence/4618ca1ca6a25449d9197ccc9b6a9fcedb5bbc545a4269841df60865c7c50a87.gz) · [Rank-198 acquisition receipt](../../../evidence/34dfaa11342f55e01e176de165fca3f78de89f82dc35b09cdfc20d3c3db0f1c7.gz)

Preparing the winning bases with flatter and fplll cost 44.17 and 45.39 CPU seconds, respectively. Hooiwagen's readout on those bases added 1.49 and 1.55 CPU seconds. The separately measured read on each earlier flatter checkpoint used 1.49 and 1.55 CPU seconds. Both acquisition receipts contain the reader digest, input basis digest, signed source row, rotation, resulting vector and original HNF coefficient.
