# Exact fixed-center search check

All three compiled graphs gave the predicted bit at the same public center \((0,0,0,0,Q'/2)\). The squared source minima are \(2,2,6\). The decision cutoff is two. In both YES cases every closest point decoded to a source vector of squared length two. The NO case selected the sentinel. [Construction](../HALF_CENTER_GLOBAL_BIT.md) · [Input choices](PROTOCOL.md)

| Source slope mod 64 | Unrounded lifts through reference | Unrounded minimum lifts | Compiled closest points | First-lane bit |
| --- | ---: | ---: | ---: | ---: |
| \(1\) | 32 | 16 | 2 | 0 |
| \(63\) | 48 | 32 | 2 | 0 |
| \(1+2X\) | 16 | 16 | 2 | 1 |

Each graph has ordinary dimension 20. The 48-bit rounding grid gives a public modulus with 5,281 bits. The check examined all 6,561 possible bounded payloads per graph. It priced the 96 lifted words through the three reference caps in the physical metric. A relative operator bound over the full real space certifies completeness and bounds the infinite Gaussian's wrong-bit probability by \(1/255\) in each case. Rounding split some ties in all three cases.

With SymPy installed, run <code>python3 -B check.py</code> from this directory. The script reconstructs the public graph row, verifies the shift in the written graph, tests exact source minima independently, and returns each recovered word to the original four-dimensional coordinates. The experiment used enumeration and an analytic probability bound. [Implementation](../../../../code/research-audits/dyadic-single-row/half-center-replay/check.py) · [Exact outcomes](../../../../code/research-audits/dyadic-single-row/half-center-replay/results.json)
