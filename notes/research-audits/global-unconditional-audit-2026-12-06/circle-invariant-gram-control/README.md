# Exact tensor and circle-Gram control

The one frozen algebra verification **passed**, including independent reconstruction of all coefficient Grams and singular dual solves. Both the original coordinates and the fixed unimodular transport give the following exact values. With `W=P^(K/2)`, `P=x3^2+x4^2`, and energy cap B=3, the sufficient exclusion test is `kappa*B^K<1`.

| Degree K | Gram | Ambient dimension | Rank | Dual norm kappa | Cap product | Excludes W nonzero? |
|---|---|---:|---:|---:|---:|---|
| 2 | Canonical | 10 | 10 | 1/8 | 9/8 | No |
| 4 | Canonical | 35 | 35 | 1/96 | 27/32 | Yes |
| 2 | Circle invariant | 10 | 4 | 1/16 | 9/16 | Yes |
| 4 | Circle invariant | 35 | 9 | 1/256 | 81/256 | Yes |

The canonical degree-four norm is **1/96**, smaller than the **1/64** obtained by merely squaring the degree-two norm. The naive squared bound has cap product 81/64 and fails. Recomputing the tensor norm therefore changes this sufficient test from failure to success. Separately, the corrected same-variable Gram already succeeds at degree two. The correction factors are exactly `binom(K,K/2)/2^K`: 1/2 and 3/8.

The input is `G=diag(1,1,4,4)`, the standard Gaussian action T, and the orthogonal projector D onto the second complex plane. Exact polynomial content and an attaining integral vector establish `q_D=x^T G D x=4P` with divisor exactly 4. The checker verifies all action/projector identities, the normalized column, and its full circle invariance. The second case uses the fixed determinant-minus-one matrix in the [protocol](PROTOCOL.md); neither its metric nor its projector is supplied in diagonal coordinates to the kernel construction.

The constructor expands the bivariate kernels `(x^T G y)^K` and `((x^T G y)^2+(x^T G T y)^2)^(K/2)`. It saves the complete integer matrices and rational vectors solving `M u=W`, including the singular corrected cases. The dual value is `W^T u`; no numerical inverse or pseudoinverse is used. Both Gram diagonals expand to the identical polynomial `q(x)^K`.

The [independent checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/circle-invariant-gram-control/check_independent.py) imports neither the constructor nor its symbolic algebra library. It reconstructs the canonical matrices from ordered real tensor features and the corrected matrices from weighted complex monomial features. Positive coefficient outer products independently certify positive semidefiniteness. A separate rational elimination solves the dual systems and checks every reported pairing. Complete inverse-Gram coordinate boxes inspect 1038 integer vectors across the two cases; each full energy<=3 ball contains nine vectors, including the origin, and lies in ker D. Changed dual norms, a changed corrected-Gram entry, and a false divisor are all rejected.

All six [frozen source hashes](../../../../code/research-audits/global-unconditional-audit-2026-12-06/circle-invariant-gram-control/freeze.json) match. The [results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/circle-invariant-gram-control/results.json) occupy 161,734 bytes and are bound by SHA256 `1c02aec5f6c9738bdd848d20999db37be887b9b45854b8104d38894f63e28755` in the [independent record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/circle-invariant-gram-control/independent_results.json). The [process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/circle-invariant-gram-control/process.json) reports 1.962253 seconds including both interpreter startups and independent checks, within the predeclared 30-second resource cap. This elapsed time is resource accounting for a single algebra check, not an optimizer benchmark. No previous frozen panel was rerun.

The elementary inequality `q>=4P` already proves the same exclusion on this input. This control establishes the two precise representation effects above; it does not establish new hard-instance SVP coverage, global acquisition of a sufficient column bank, or a compressed implementation at arbitrary degree. Both construction methods here explicitly expand the small degree-two and degree-four coefficient spaces.
