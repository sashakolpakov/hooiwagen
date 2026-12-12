# Compact exact tensor-certificate verification

The single frozen run passed all 25 prescribed cases in **1.818 seconds**,
including process startup and both independent checkers. The implementation
contracts supplied factored tensor certificates exactly without allocating
the full symmetric tensor space. It does not discover certificates or supply
a global quasipolynomial SVP algorithm.

The [protocol](PROTOCOL.md), [panel](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/panel.json), implementation and checkers
were sealed in [freeze.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/freeze.json) before execution. The unchanged
[raw results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/run/results.jsonl), [summary](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/run/summary.json) and
[process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/process.json) retain every decline and resource stop. The
30-second aggregate cap included all verification; it was not reached.

## Implemented operation

For a positive integral Gram matrix `G`, common degree `k`, and products

\[
P_i(x)=\prod_a(\ell_{ia}x)^{m_{ia}},\qquad
A_{ab}=\ell_{ia}^{T}G^{-1}\ell_{jb},
\]

[verifier.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/verifier.py) computes the exact inherited tensor dual Gram

\[
K_{ij}=\frac{\prod_b m_{jb}!}{k!}
 [y^{m_j}]\prod_a\left(\sum_b A_{ab}y_b\right)^{m_{ia}}.
\]

This is the repeated-factor permanent divided by `k!`; in particular the
squared dual norm of `xy` for `G=I` is `1/2`. The implementation clears the
pairing denominators, uses integer coefficient updates, discards states
exceeding the target multiplicities, and selects the smaller of the two
coefficient orientations. Pure-power targets use a direct product of powers.
The formula and its scope are proved in
[the companion note](../COMPACT_TENSOR_GRAM_AND_COMPOSITION.md).

For nonnegative rational weights, the verifier removes zero weights and
checks `diag(1/a_i)-K` positive semidefinite by exact rational Schur
elimination, including zero-pivot cases. It independently checks that each
active integral covector is even on every supplied lattice-kernel column and
odd on the supplied coset representative. Only a passing PSD check and the
strict inequality `sum(a_i)>B^k` certify exclusion of energy at most `B` on
that coset. A valid PSD portfolio can therefore return `verified` without
excluding the requested threshold.

The reusable entry point is `run_case(case, work_limit, bit_limit)`; `Kernel`
and `Work` expose the underlying exact contraction. Inputs follow
[panel.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/panel.json). The archived `run_once.py` deliberately refuses to
overwrite an existing run.

## Measured compressed work

The nonorthogonal tests use `G=2I`, factors `x+y` and `3x+y`, and equal
multiplicities `k/2`. These are arithmetic controls for dense repeated-factor
contraction, not supplied SVP certificates. Independent checks use the closed
sum

\[
K(P,P)=\binom{2m}{m}^{-1}
\sum_{j=0}^{m}\binom mj^2 5^j4^{m-j},\qquad k=2m.
\]

| Case | Whole case seconds | States scanned | Transition attempts | Peak live states | Largest observed integer bits |
|---|---:|---:|---:|---:|---:|
| Nonorthogonal degree 128 | 0.01456 | 4,224 | 8,448 | 65 | 855 |
| Nonorthogonal degree 512 | 0.22905 | 66,048 | 132,096 | 257 | 4,430 |
| Nonorthogonal degree 1024 | 1.17460 | 263,168 | 526,336 | 513 | 9,878 |
| Dimension 64, degree 1024 supplied certificate | 0.03784 | 1,024 | 2,048 | 1 | 8,770 |

The degree-1024 nonorthogonal answer has numerator and denominator bit
lengths 2,124 and 1,016. Its 526,336 transitions include all 1,024 capacity
rejects. The dimension-64 certificate has two orthogonal covector types and
three products, so five of its six dual entries use the pure-power shortcut.
Its remaining coefficient calculation has only one live state per layer.
All 128 kernel-column parity tests and 12,288 bilinear entry examinations are
included. Exact Gram preparation took 0.02839 seconds and kernel contraction
0.00839 seconds within its whole-case time. Its symmetric tensor dimension
would be `binom(1087,1024)`, about `1.55e103`; that space was not materialized.
The corresponding overweight certificate was rejected in 0.02841 seconds.
These orthogonal forms are deliberately structured verifier controls.

The complete main phase took 1.55719 seconds. Independent kernel checking
took 0.13253 seconds including its process startup, and independent
amplification checking took 0.05556 seconds. The parent process wall time was
1.81755 seconds. Across all cases the instrumentation recorded 673,183
transition attempts and 336,592 states scanned, including work before the
two resource stops. One interrupted transition stops before being classified
or updated, so aggregate attempt counts need not equal completed updates
plus rejects. For every completed case that identity was checked exactly.

The generic coefficient box has size at most `prod_b(m_jb+1)` and the
straightforward bound is `O(k*t_j*prod_b(m_jb+1))` arithmetic operations.
This depends on the numerical degree and the multiplicity pattern, not just
their binary encoding. The observed peak state count can be much smaller.
Exact output size, arithmetic on large integers, and native matrix inversion
remain costs. Instrumented work counts are not bit-operation counts;
observed integer sizes exclude hidden native-arithmetic temporaries. Neither
generic permanent evaluation nor arbitrary certificate acquisition has been
made quasipolynomial by these tests.

## Independent controls and retained declines

[check_kernels.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/check_kernels.py) imports no verifier. For dimension at
most three and degree at most four it constructs the inherited tensor Gram
from ordered tensor words, expands the products independently, and compares
all 216 dual entries. It checks 192 principal minors instead of repeating the
verifier's Schur procedure. The largest explicit symmetric dimension is 15.
High-degree checks use the binomial identity above, pure-power identities and
the orthogonal repeated-factor formula. Its
[saved result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/independent_kernel_results.json) passed.

The 25 outcomes are five computed kernels, twelve verified portfolios, four
PSD rejections, two invalid inputs and two intentional resource stops. The
rejections include overweight Gaussian and dimension-64 portfolios, the
fixed tensor Gram for the quartic example below, and a zero Schur pivot with
a nonzero row. Invalid parity and negative weight inputs are retained. The
threshold-equality control verifies PSD but correctly does not exclude.
Zero-weight removal succeeds even when the unused covector is not odd.

The work-limit control reports 17 attempted instrumented operations at a
limit of 16. The bit-limit control stops on a 65-bit stored integer at a
64-bit ceiling. Both return `incomplete` and `excludes=null`, with no kernel
or certificate conclusion. Neither is counted as an optimizer success.

## Same-variable amplification and its exact scope

The separate [amplification fixture](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/amplification.json) and independent
[polynomial checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/check_amplification.py) preserve the distinction between
the fixed inherited tensor Gram and a freely chosen polynomially equivalent
Gram. Write

\[
q=(x+y+z)^2+x^2+y^2+z^2,\qquad
m=(x^2,y^2,z^2,yz,xz,xy).
\]

The checker expands the exact identity

\[
q^2-\tfrac{10}{3}(x^2y^2+x^2z^2+y^2z^2)=m^T M m
\]

and verifies the supplied rational `M` positive definite. Its difference
from the inherited tensor Gram is a Veronese-null polynomial identity. The
same coordinate-product weights fail the fixed-Gram kernel test, with a
negative principal minor `-32/9`. This establishes genuine extra Gram
freedom. On the coordinate-odd coset, the coordinate quadratic portfolio
gives `q>=3`, while the quartic gives `q^2>=10`. However `q=4 mod 8`, so the
quadratic bound already rounds to the exact minimum four.

For the separately frozen `q8=8q+x^2`, the coordinate quadratic optimum is
25 and the final energy grid is `q8=1 mod 8`; rounding that final bound leaves
25. The quartic excludes `q8<=25`, so the next attainable level is 33,
witnessed by `(1,1,-1)`. This improves the fixed coordinate portfolio plus
rounding of the final objective only. Rounding the auxiliary `q` first also
proves 33 without quartics, and allowing the additional odd linear form
`x+y+z` gives the same conclusion at degree one. Thus this is no separation
from arbitrary derived congruence reasoning or all odd-covector portfolios.

The checker also independently expands the Boolean same-variable identity
and verifies its degree-two pseudomoment matrix. All identities, PSD tests,
maximal affine moduli, and attained minima are recorded in
[amplification_results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/compact-tensor-certificates/amplification_results.json). See
[the proof audit](../TENSOR_DIAGONAL_AMPLIFICATION_EXAMPLE.md) for the exact
Boolean and lattice domains. These controls validate compact proof
verification and the user's tensor-composition route; universal certificate
existence and efficient acquisition remain unresolved.
