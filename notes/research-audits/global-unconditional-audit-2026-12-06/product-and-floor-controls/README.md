# Product-kernel and arithmetic aggregation controls

The single frozen run passed in 6.319 seconds including process startup
(5.790 seconds measured inside the worker). The 60-second subprocess cap
was not reached. No rerun or source correction was needed.
[Protocol](PROTOCOL.md), [pre-execution hashes](../../../../code/research-audits/global-unconditional-audit-2026-12-06/product-and-floor-controls/freeze.json),
[source](../../../../code/research-audits/global-unconditional-audit-2026-12-06/product-and-floor-controls/check.py), [process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/product-and-floor-controls/run.json), [exact results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/product-and-floor-controls/results.json).

The product cases separately compare the local 2r-variable contraction
and field norm with ambient inverse-metric contraction of explicitly
expanded Pfaffian polynomials. Each has two written factors.

| n | r | Metric | lambda | Exact cross kernel |
|---|---|---|---|---|
| 2 | 2 | Nonorthogonal integral module shear | 3/2 | 1556/81 |
| 4 | 1 | Field value 3+sqrt(2) | 2 | 147163/210 |

These check covariance transpose, local/global factorials and the
nontrivial real-field norm. They do not establish successful threshold
certificate acquisition. The root's separately frozen single-polynomial
panel is not duplicated here.

The floor-sum panel matches 13,200 literal nonnegative energy-pair
counts: every h modulo m, m=1,...,32, and caps 0,...,24. It finds
minimum 6 at (h,m)=(5,16), and minimum 4 at (17,32). At modulus 2^256,
the h=m-1,0,5 cases return minima m,1,6 in 774,773,1033 recursive
calls. The saved `max_bits` is the maximum bit length of a recursive
argument, not every multiplication result. The frozen protocol's phrase
"256-bit modulus" means the exponent-256 control; its exact written
modulus has 257 bits. The run records that value without truncation.

The large arithmetic cases avoid numerical modulus/energy enumeration.
They certify the declared two-energy relaxation, not physical-vector
existence. All tiny explicit expansions and literal enumerations are
independent finite references and are not part of an asymptotic solver.
