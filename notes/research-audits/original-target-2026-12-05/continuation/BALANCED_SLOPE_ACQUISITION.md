# Balanced two-track slopes and exact radix fibers

A congruence $x(t)+h\,y(t)=0\bmod Q$, with $Q=t^n+1$, gives an arithmetic way to propose lower-dimensional restrictions of the original coefficient metric. Writing $y=X^jv$ and prescribing the two exact integer evaluations $A=x(t),B=v(t)$ fixes one such restriction. Its minimum cost is exactly $F_n(A)+F_n(B)$ where $F_n(a)$ minimizes $\sum d_i^2$ over $\sum t^i d_i=a$. Every pair lies in the planar lattice $\Gamma_j=\{(A,B):A+ht^jB=0\bmod Q\}$. The zero pair has a nonzero kernel candidate of cost $t^2+1$: the lowest nonzero digit of a stream with literal evaluation zero must be a multiple of $t$, and a second nonzero digit is needed. The polynomial $t-X$ attains this bound. [Dyadic decimation](CYCLE_DECIMATION_AUDIT.md) · [Frozen rule](../../../../code/research-audits/original-target-2026-12-05/continuation/balanced-slope-acquisition/protocol.json)

## What the selected fibers guarantee

Gauss-reduce $\Gamma_j$ to a basis $a_j,b_j$, with $\|a_j\|\le\|b_j\|$ and $2|\langle a_j,b_j\rangle|\le\|a_j\|^2$. The frozen selection tries every $k a_j+l b_j$ with $|k|,|l|\le8$, except zero, for all $0\le j<n$. It checks the zero pair separately. The basis choices, swaps, rounding and signs are fixed in the protocol. At cap $T=t^2+1$ an affordable digit has $|d_i|\le t$. After $i$ digits have been processed the remaining quotient differs from $A/t^i$ by at most $t(1-t^{-i})/(t-1)$; for $t\ge 4$ there are at most three possible integer quotients. For each one the next digit must be congruent to it modulo $t$. This gives exact capped pricing in $O(n)$ bounded-state transitions using integer arithmetic of polynomial bit length. The finite selector has $288n$ nonzero proposals, irrespective of the numerical modulus. Shortest-vector retention by this menu is a separate question.

There is a sufficient literal support condition. Assume $\lambda_1^2(\Gamma_j)\ge Q/16$ for every $j$, and let $m=n/2$. Suppose each physical track of a word of energy at most $t^2+1$ can be rotated into **its own contiguous window of $m$ coefficients**. A simultaneous rotation and choice of relative shift bring the tracks to positions $0,\ldots,m-1$ independently. By Cauchy–Schwarz,
$$
 A^2+B^2\le(t^2+1)(Q-2)/(t^2-1).
$$
For each Gauss basis write $M_j=\|a_j\|^2$. Its determinant and reduction inequalities give $M_j\le2Q/\sqrt3$ and $\|b_j\|^2\le Q^2/M_j+M_j/4\le(16+1/(2\sqrt3))Q$. Cramer's rule therefore bounds both integer coefficients by
$$
 \max(|k|,|l|)\le\sqrt{(16+1/(2\sqrt3))(t^2+1)/(t^2-1)}.
$$
For $t\ge 17$ the right side is less than 4.1; the integral coefficient height is at most four. Thus the frozen menu necessarily acquires a word at least as good as each window-supported word. This covers above-first-grade digit components. If one specifically wants the minimum **subject to** these two support windows, replacing $F_n$ by $F_m$ prices only the admissible positions. The window condition constrains the hidden minimum when the desired output is unrestricted SVP. It was proved after the protocol was fixed, and no input was selected for satisfying it.

## Study design

The prospective panel contains two deterministic SHA-256 slopes per $(n,t)$ for $n=4,8,16$ and $t=17,41$. Unit slopes were admitted only when the least planar shortest squared length across all relative rotations lies in $[Q/16,Q]$ and one of the deterministic minimizing first Gauss vectors is primitive. This proves that the earlier row parameter $M_*$ equals this least squared length. There were 61 input draws for 12 slots; 24 failed the distinct/unit filter and 25 failed the balance/primitive filter. Every rejection is recorded. The degrees are fixed, the slopes are generic within these arithmetic filters, and the sample sizes do not estimate an asymptotic success probability. [Input and generator log](../../../../code/research-audits/original-target-2026-12-05/continuation/balanced-slope-acquisition/screening.json) · [Frozen input matrices and planar bases](../../../../code/research-audits/original-target-2026-12-05/continuation/balanced-slope-acquisition/inputs.json)

The frozen manifest SHA-256 is `202721f9a067c1f5722107af0090b1bde6bed2eafc0c358e1b1368aebb4d3d5f`. All selected pairs were priced before comparing with physical reference minima. The reference builds the full index-$Q$ congruence basis in dimension $2n$. A PARI/GP witness gives an upper bound, then exact rational LDL enumeration certifies the minimum and its full shell with five million nodes and 90 seconds allowed per input. A separate FLINT lattice-LLL calculation provides the smallest ordinary basis-column energy. Each returned witness was checked for its integral energy and original congruence. [Implementation](../../../../code/research-audits/original-target-2026-12-05/continuation/balanced-slope-acquisition/run.py) · [Dependency hashes](../../../../code/research-audits/original-target-2026-12-05/continuation/balanced-slope-acquisition/manifest.json)

## Certified results

The frozen menu attained the ambient minimum on **2/12** cases, both at degree four and base 17. It improved on using the first Gauss vector alone in all twelve cases. The ordinary FLINT lattice-LLL basis contained a shortest vector on ten inputs. The menu added one success on an LLL miss, degree four, base 17, slot 1, making the union 11/12. At degree sixteen, base 17, slot 1, the menu returned 92, the LLL baseline returned 50, and independent complete enumeration certified 44. The 2D balance parameter $M_*/Q$ ranged from 0.0849 to 0.564 and $M_*/t$ from approximately 1,400 to $1.52\cdot10^{23}$. All twelve references completed with no censoring. [Evaluation](../../../../code/research-audits/original-target-2026-12-05/continuation/balanced-slope-acquisition/evaluation.json) · [Reference shells](balanced-slope-acquisition/truth/)

| Degree | Base | Slot | First Gauss ± column | Whole menu | LLL | Ambient minimum | Smallest Gauss coefficient height on any signed shortest orbit |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 17 | 0 | 36 | 14 | 14 | 14 | 1 |
| 4 | 17 | 1 | 70 | 26 | 28 | 26 | 3 |
| 4 | 41 | 0 | 396 | 70 | 60 | 60 | 48 |
| 4 | 41 | 1 | 250 | 80 | 38 | 38 | 28 |
| 8 | 17 | 0 | 112 | 52 | 30 | 30 | 316 |
| 8 | 17 | 1 | 152 | 48 | 26 | 26 | 38 |
| 8 | 41 | 0 | 642 | 220 | 72 | 72 | 3,286 |
| 8 | 41 | 1 | 362 | 264 | 68 | 68 | 1,269 |
| 16 | 17 | 0 | 246 | 142 | 38 | 38 | 1,943,265 |
| 16 | 17 | 1 | 290 | 92 | 50 | 44 | 1,430,030 |
| 16 | 41 | 0 | 1,312 | 722 | 114 | 114 | 4,467,633,891 |
| 16 | 41 | 1 | 1,682 | 582 | 108 | 108 | 13,062,787,899 |

All 32,256 planned nonzero planar proposals were attempted. 3,642 exceeded the single-coordinate cap, 14,692 exceeded the cap on the sum, 13,316 returned new witness vectors within their input case, and 606 repeated a witness. The run computed 30,913 distinct absolute scalar prices across the twelve separate caches and used 33,599 cache hits. The pricing DPs visited 503,993 quotient states and tried 655,242 digit transitions, with at most three simultaneous quotient values. Selector wall times summed to 6.72 case-seconds; reference subprocess times summed to 189.68 case-seconds and the reference charged 2,284,526 exact certification nodes. The independent reference used its own LLL and GP witness generation in addition to counted nodes. Timing sums are local observations under parallel execution. [Every proposal and outcome](balanced-slope-acquisition/select/)

The last column is a **post-selection diagnostic**. For every certified shortest word and every allowed relative shift it recomputes the two literal track evaluations and their exact coordinates in the frozen Gauss basis using Cramer's rule. At degree sixteen, base 41, slot 1, every shortest word misses the entire menu until a coefficient height of at least 13,062,787,899 is allowed. At the frozen maximum of eight, only two of the panel's thirteen signed minimum orbits were acquired. The surviving orbits each contributed two words in the prescribed fibers before rotation closure. None of the thirteen orbits had both tracks supported on half windows; the two positive cases thus go beyond the sufficient support condition. The larger cases have long contiguous supports in both tracks. A simple small enlargement of the coefficient window cannot recover those four degree-sixteen outcomes. These data give no impossibility result for different arithmetic acquisitions. [Per-orbit support lengths and required heights](../../../../code/research-audits/original-target-2026-12-05/continuation/balanced-slope-acquisition/posthoc-shell-geometry.json) · [Independent post hoc calculation](../../../../code/research-audits/original-target-2026-12-05/continuation/balanced-slope-acquisition/shell_geometry.py)

From the repository root, use the following commands to repeat the frozen experiment; the last command computes the separate support diagnostic.

```sh
d=research-audits/original-target-2026-12-05/continuation/balanced-slope-acquisition
python3 -B "$d/run.py" select --jobs 3
python3 -B "$d/run.py" truth --jobs 3
python3 -B "$d/run.py" evaluate
python3 -B "$d/shell_geometry.py"
```
