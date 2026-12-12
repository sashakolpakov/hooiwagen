# Exact finite gates for a centered single filter

All 80 planted metrics passed the affine-ideal congruence. The exact Chebyshev sign was favorable in 44 cases. Requiring the sum trace and final enumeration gates retained 41 cases. Using the specific arbitrary-center decoder ball from the main proof in place of the trace gate retained 30. Every case completed. A missed sufficient gate leaves shortest-vector recovery on that input undecided. [Primary theorem](../../../../RATIO_TO_SUM_FILTER_ACQUISITION.md) · [Frozen protocol](../../../../../code/research-audits/original-target-2026-12-05/continuation/pure-filter-ratio-panel/protocol.json) · [All exact results](../../../../../code/research-audits/original-target-2026-12-05/continuation/pure-filter-ratio-panel/result.json)

| Degree | Law | 11/4 ratio | Exact Chebyshev | Sum trace | Terminal χ | Decoder ball | Cheb + trace + χ | Cheb + ball + χ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 8 | signs | 3 | 3 | 8 | 8 | 3 | 3 | 3 |
| 8 | ternary | 3 | 3 | 7 | 6 | 7 | 2 | 2 |
| 16 | signs | 7 | 7 | 7 | 8 | 4 | 6 | 3 |
| 16 | ternary | 4 | 4 | 7 | 8 | 5 | 3 | 2 |
| 32 | signs | 5 | 5 | 8 | 6 | 8 | 5 | 5 |
| 32 | ternary | 5 | 5 | 8 | 8 | 5 | 5 | 2 |
| 64 | signs | 4 | 4 | 8 | 7 | 7 | 4 | 4 |
| 64 | ternary | 2 | 2 | 8 | 7 | 5 | 2 | 2 |
| 128 | signs | 6 | 6 | 8 | 8 | 3 | 6 | 3 |
| 128 | ternary | 4 | 5 | 8 | 8 | 6 | 5 | 4 |
| **All 80** | | **43** | **44** | **77** | **74** | **53** | **41** | **30** |

There were eight seeds per row. Both degrees k=127 and k=128 gave exactly the same 44 positive Chebyshev signs. The ranks are 128 and 129 respectively. The conservative ratio cutoff 11/4 lost one additional input, degree-128 ternary seed 4, where the norm ratio was approximately 2.75482. It passed the trace and χ tests. The conservative three-gate count is therefore 40/80. The full ledger includes all 36 exact Chebyshev rejections, 3 trace rejections, 6 χ rejections and 27 decoder-ball rejections, including overlaps. No timeouts or singular draws occurred. At degree 128 the joint counts were 11/16 for the trace route and 7/16 for the explicit ball. These finite observations do not locate an asymptotic success threshold.

## Arithmetic and reproducibility

Independent fixed streams draw coefficients from ±1 or from −1,0,1 by rejection sampling SHA-256 bytes. The code, seeds, complete coefficient vectors, both Chebyshev degrees, rational gates and case time limit were fixed before the run. The protocol SHA-256 is `72c8ee8d0ad4860eebf014a61a30490fc42ea9a1064f695a7495e048f1d683ba`. Run `python panel.py run` inside this directory in an environment with python-flint 0.9.0. On Apple arm64 the run took 2.87 seconds elapsed using four independent subprocesses at a time, with 11.46 seconds of summed case wall time and a maximum of 0.168 seconds. This measures only the listed algebra checks. [Source](../../../../../code/research-audits/original-target-2026-12-05/continuation/pure-filter-ratio-panel/panel.py) · [Draws](../../../../../code/research-audits/original-target-2026-12-05/continuation/pure-filter-ratio-panel/inputs.json)

For each nonzero filter put h=f f̄, z=h+τh, y=h/τh. Resultants with Xⁿ+1 give the positive norms H=N(h), Z=N(z). The code checks (τh)y=h, y⁻¹y=1, and N(h)=N(τh); hence the generated ratio ideal A=(hR)/(τhR)=yR has norm one. The reduced power-basis denominator of y is odd and its numerator reduces to 1 modulo 2 in every case. Take r as the least positive integer in A. Equivalently r is the smallest integer clearing A⁻¹, computable from any basis. In this supplied chart this is the denominator of y⁻¹ since all columns of its multiplication matrix are signed rotations. The program verifies r/y and (y−r)/(2y) are integral, so r∈A and y∈r+2A globally. The integer representative exceeds one in 71 cases. This checks the ideal identity and full affine residue in a supplied principal chart; extracting the value ideal from a disguised Gram is a separate operation.

Set R=(Z/H)^(1/n) and d=k+1. The strict log inequality in the question is equivalent to R^(2kd) d^d < 2^(2k²+kd). We enclosed R between adjacent dyadics by an exact integer nth root, then used the upper or lower endpoint to settle the sign. Twelve fractional bits sufficed for every case at both degrees. The separate 11/4 test is 4ⁿZ<11ⁿH; substitution verifies 11/4 is below the strict threshold at both degrees. The trace test is (2 av(z))ⁿ < 3ⁿ Z. The terminal test uses χ=av(h)av(1/h), with the inverse obtained by the extended polynomial Euclidean algorithm. No floating-point value determined a pass.

The arbitrary-center comparison uses c=(4/3) floor(2³²GM(z))/2³². The relative tolerance is within 1/n in this panel because Z is a positive integer and n≤128. The norm of z−c is computed in the coefficient metric by exact normalized trace. With q its squared norm, the inequality (441q/400)^(n/2)≤Z tests membership in the closed ball of radius 20GM(z)/21. The trace gate and ball gate are alternative sufficient conditions; one does not imply the other in the theorem. These trials examine the planted quantities only. They do not acquire a scalar, run a quantum filtration or decoder, or certify any sample's shortest shell.
