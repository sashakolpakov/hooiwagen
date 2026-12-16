# First and second shells in rank-256 principal ideals

Both generators below belong to the official rank-256, conductor-512, seed-zero ideal $I$. All lengths are squared Euclidean lengths in the 256 original integer coefficients. In each principal ideal $uR$, each of the first two occupied shells consists of exactly 512 signed rotations.

| Generator $u$ | First | Second | Second representative | Hooiwagen, CPU / wall seconds | Stock fplll, CPU / wall seconds |
|---|---:|---:|---|---:|---:|
| Pumped section | 467,271,775 | 767,981,458 | $(1+X^{29})u$ | 1.52 / 4.49 | 5.46 / 17.08 |
| One-row exchange | 531,445,611 | 810,032,458 | $(1+X^3)u$ | 3.33 / 9.58 | 5.75 / 15.02 |

Each serial run started with the same signed generator and included original HNF checks, basis formation and verification of all 1,024 output words. Hooiwagen also certified completeness in two row orders. Stock fplll 5.5.0 enumerated in 255 dimensions after fixing the last coefficient. Prepending proved LLL took the stock totals to 6.30 and 6.58 CPU seconds. One-time compilation took 0.97 CPU seconds for Hooiwagen and 2.04 for the stock adapter. Run `python3 -B compare-fplll.py` to repeat the comparison. [Measured CPU and wall times](fplll-comparison.json) · [Stock adapter](fplll-split.cpp) · [Matched timing driver](compare-fplll.py)

To certify completeness, the search chooses a rotation whose reversed sequence of absolute multiplier coefficients is lexicographically maximal. Every nonzero signed orbit has such a representative with positive first inspected coefficient. A competing suffix that is already larger than the prefix of the same length excludes the current branch. The two row orders use odd strides modulo 256, so each rotation acts cyclically in either order. A certified lower Gram matrix bounds the integer traversal. The verifier reprices the surviving multipliers in the original basis and checks all four signed sets against their SHA-256 digests.

For odd $j$, $1+X^j$ has even coefficient sum and absolute norm two. It therefore generates the index-two ideal of multipliers with even coefficient sum. The first-shell multipliers $\pm X^k$ lie outside that ideal. The 256 rotations of the displayed second-shell word give an integral basis of the corresponding index-two subideal and attain all its successive minima. The two principal ideals have indices of 1,028 and 1,033 bits in $I$, respectively. In either ordering of the two generators $u,v$, the least denominator of $v/u$ equals $[I:uR]$. Thus $I=uR+\mathbb Z v$.

Run `python3 -B verify-two-shells.py` with Python, NumPy, python-flint, threadpoolctl and a C++17 compiler. Checking the two scalar orders took another 0.104 CPU seconds together. The acquisition clocks are reported with the signed words. [Input vectors and node counts](two-shells.json) · [Verifier](verify-two-shells.py) · [Integer traversal](two-shells.cpp) · [Acquisition](../attained-words-dec16/README.md)

## Both shells in the 22,916,609-fold enlargement

Adjoining the split prime of norm 22,916,609 at residue 1,170,009 enlarges the pumped word's principal ideal to a full-dimensional integral subideal $J$. Its remaining index in the official ideal has 1,004 bits. Every word added by the enlargement has squared length at least **779,078,696**. Thus the complete signed shells at **467,271,775** and **767,981,458** survive in $J$.

Run `python3 -B verify-enlarged-shells.py` to check the original basis, both principal shells and the additional cosets. A 48-coordinate search through 780,000,000 assigns lower prices to all scalar residues. Only 420 nonzero labels need prices below that cutoff. Averaging over all 512 signed rotations in each residue orbit gives the stated lower bound. The projected traversal used 529,748,907 visits. A clean replay from the archived inputs took 47.48 CPU seconds including compilation, with 42.32 CPU seconds in that traversal. The earlier first-shell-only test took 1.13 CPU seconds after compilation. [Both-shell replay](verify-enlarged-shells.py) · [Original data and certified form](data.json.gz) · [First-shell replay](README.txt)
