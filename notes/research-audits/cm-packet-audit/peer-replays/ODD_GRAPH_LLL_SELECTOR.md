# Gram-LLL supplied a qualifying word on one of three odd graphs

The independent replay reproduced all 256 prime–column probes in 6.138 seconds total under a 20-second cap. There were 253 membership rejections. The remaining three probes recovered the same native sublattice on the degree-32, prime-three fixture. A single root query returned 128 signed roots spanning all 64 dimensions and verified their orthogonal frame. The two repeated preimages reused that result. No root query timed out or exceeded the distinct-query cap. [Command, source hashes, elapsed time and complete output](../../../../code/research-audits/cm-packet-audit/peer-replays/odd-graph-lll-selector.json)

| Degree | Native prime | Probes | Columns at lowest LLL energy | Native preimage hits | Parent squared minimum |
|---:|---:|---:|---:|---:|---|
| 16 | 3 | 64 | 6 at energy 2 | 0 | 2 |
| 16 | 11 | 64 | 7 at energy 2 | 0 | 2 |
| 32 | 3 | 128 | 3 at energy 6 | 3 at prime 3, columns 1–3 | 2, 4 or 6 |

Every column was primitive. The program generated its candidate preimages from the scrambled Gram and action before comparing them to native coordinates. The degree-32 independent minimum search hit the three-second cap. Its even Gram and the three witnesses give the range shown. This selector run ends at the recovered frame and does not enumerate the fresh parent shell. The two degree-16 minima were already certified by a separate exact shell replay. [Selector implementation](../../../../code/experiments/one_word_lll_selector.gp) · [Degree-16 shell replay](ODD_GRAPH_WEAK_WORD.md)

For the degree-32 slope in the source, take the odd-code input track $1+X^{-1}+X^{-3}$. Its three nonzero sites are 0, 31 and 29 modulo the negacyclic relation $X^{32}=-1$. Its image is $X^5(1+X^{16})(1+X+X^3)$, with six distinct sites 5, 6, 8, 21, 22 and 24 modulo three. Thus the actual odd distance is at most nine, which excludes the high-distance premise $d_3>36$. The positive test exercises the alternative promise that the word belongs to the target sublattice after normalization. The archived protocol SHA-256 matches the digest embedded in the selector source, `b4a2d25388b34c3f1fdbce92f89562d9333bbbed457aef7c86e6811e987628ef`. [Archived protocol](../../../../code/research-audits/odd-graph-lll-protocol.txt)
