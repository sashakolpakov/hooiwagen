# Simultaneous full-span costs along a one-place metric continuation

The full-span product grows exponentially in the coefficient bit length on the published quartic binomial row. At $t=1$, the bit-length-1,021 Gram has $\log_2 P=50.08$ and the bit-length-2,835 Gram has $\log_2 P=145.69$, where $P=\lambda_N^2(G)\lambda_N^2(G^{-1})$. Both values use the **exact** squared successive minima on each side. In the larger case, even a single line in the kernel contributes at least **14,965,467,943,370,701,743,853** distinct physical points to the primal ball through its last successive minimum. An algorithm that explicitly lists that whole ball must pay for those points. The minimum alone, or an algorithm that treats the kernel separately, can cost much less.

All 15 predetermined rational endpoints completed. No approximate quantum sampling or counting entered the calculation. [Frozen inputs](../../../../../code/research-audits/original-target-2026-12-05/continuation/one-hot-continuation-products/cases.json) · [Exact fractions, full-rank witnesses and work counters](../../../../../code/research-audits/original-target-2026-12-05/continuation/one-hot-continuation-products/results.json) · [Original one-place construction](../../../../ONE_HOT_FOURIER_PLACE.md)

## Panel and cost

A row $(a,1)$ defines $G(t)=I+t(a,1)^*w(a,1)$ on two tracks. The Gaussian control uses degree two, $a=1$, $w=2^{96}$. There is only one complex place there. The two degree-four cases use the published row $a=-2+X$, source cap 10, and the published weight $w=((2+X+X^{-1})/3)^{16d}$. At bulk precision 32 its prescription gives $d=36$, exactly the binomial fixture in the original replay. Raising only the requested precision to 96 gives $d=100$. At the second place the penalty is at most $9((2-\sqrt2)/3)^{16d}$ for $0\le t\le1$, below either corresponding $2^{-k}$. Thus these cases have a genuine cold second place throughout. [Original weight generation and row](../../../../../code/experiments/one_hot_fourier_place.py)

| Path | $t=0$ | $t=2^{-48}$ | $t=2^{-24}$ | $t=1/4$ | $t=1$ |
|---|---:|---:|---:|---:|---:|
| Degree 2, equal tracks | 0 | 47.00 | 71.00 | 93.00 | 95.00 |
| Degree 4, binomial, $k=32$ | 0 | 26.15 | 37.95 | 49.21 | 50.08 |
| Degree 4, binomial, $k=96$ | 0 | 121.51 | 133.82 | 144.49 | 145.69 |

Entries are $\log_2 P$ rounded to two decimals. At the two quartic endpoints the largest primal squared minima are respectively about $5.56089\cdot10^{15}$ and $3.35948\cdot10^{44}$. Both largest dual squared minima are close to $0.21428571$; the exact rational numbers are in the ledger. For the Gaussian row the product is $(1+t2^{96})^2/(1+2t2^{96})$. Indeed a word outside the sum-zero kernel costs at least $1+t2^{96}$ and unit basis words attain it. The inverse Gram is isometric to the primal Gram divided by $1+2t2^{96}$, by a sign change on one track. This identity independently verified all five Gaussian results.

## Why this growth persists

Write $M=1+a\bar a=6-2(X+X^{-1})$ on the quartic path, so its two values are $6\mp2\sqrt2<9$. For a primal word $(x,y)$ put $u=ax+y$. Completing the square gives an unavoidable cost governed by $C=tw+M^{-1}$:
$$
 q_G(x,y)=\|x-M^{-1}\bar a u\|_M^2+\|u\|_C^2 .
$$
Any full-rank primal set includes a nonzero $u$. Its absolute field norm is a positive integer, so arithmetic-geometric mean gives $\|u\|_C^2\ge\sqrt{C_0C_1}\ge\sqrt{tw_0/9}$ in the normalized coefficient metric. On the dual side put $v=x-\bar a y$ and $h=1+twM$. There the identity is
$$
 q_{G^{-1}}(x,y)=\|y+M^{-1}av\|_{Mh^{-1}}^2+\|v\|_{M^{-1}}^2 .
$$
A full-rank dual set includes a nonzero integral $v$, hence its largest cost is at least $1/9$. Thus at $t=1$ the full-span product satisfies
$$
 P\ \ge\ \sqrt{w_0}/27
 =\frac1{27}\left(\frac{2+\sqrt2}{3}\right)^{8d}.
$$
The degree and row stay fixed, and the numerators and denominators of the Gram entries have $O(d)$ bits. Moreover the transparent kernel word $(1,-a)$ has cost six. At primal cutoff $T=\lambda_N^2(G)$, its signed integer multiples give at least $2\lfloor\sqrt{T/6}\rfloor+1$ points. This is an output-size obstruction to full-ball continuation. It does not rule out adaptive metric changes, separate subspace handling, or a search that seeks one shortest vector.

## Exact certification and reproduction

For each side the code checks the appropriate square-completion identity entry by entry. It finds the exact kernel minimum in dimension $n$ and the least cost outside the kernel in a second dimension-$n$ search. For the latter it takes a shortest projected word and its exact affine closest completion as an initial upper bound, enumerates all projected candidates through that bound, and prices every nonzero candidate by exact affine CVP. When the kernel is cheaper, a kernel minimizer and a least outside word each supply a full degree-$n$ rotation orbit. Together the two orbits span the two tracks, certifying every successive minimum. When the outside word is cheaper, the program enumerates all fibers through the kernel price and ranks the complete physical sublevel sets. It checks every output witness and the full rank in the original Gram or its rational inverse.

Over 30 primal/dual problems, the program priced 720 nonzero projected candidates, made 750 affine closest-point calls and 20,812 bounded ellipsoid calls, visited 154,980 nodes (12,815 empty integer intervals), and retained 50,203 ellipsoid leaves across nested and repeated searches. There were 27,526 physical words in the branches that used full enumeration through the kernel price. Summed per-endpoint wall time was 1.94 seconds with up to two concurrent processes; the per-endpoint budget was 15 seconds. [Exact GP implementation](../../../../../code/research-audits/original-target-2026-12-05/continuation/one-hot-continuation-products/check.gp) · [Protocol](../../../../../code/research-audits/original-target-2026-12-05/continuation/one-hot-continuation-products/protocol.json)

The effective pre-outcome manifest SHA-256 is `e56269e38b098e143232298bc3f5654a54e2c1682ce20665194a5f1c523141af`. A help lookup before any numerical run showed the initial source used an unavailable GP block-diagonal constructor. The effective freeze records its replacement by explicit matrix concatenation and preserves the original code and manifest. No endpoint, success criterion, or budget changed. For a rerun, copy the folder and the original generator at its relative path, omit the copied `results.json`, and run `python3 -B run.py run` in the copied folder. The driver checks hashes and refuses to overwrite the ledger. [Effective manifest](../../../../../code/research-audits/original-target-2026-12-05/continuation/one-hot-continuation-products/manifest.json) · [Initial manifest](../../../../../code/research-audits/original-target-2026-12-05/continuation/one-hot-continuation-products/manifest-before-preflight-fix.json) · [Driver](../../../../../code/research-audits/original-target-2026-12-05/continuation/one-hot-continuation-products/run.py)
