# Local polynomial coefficients acquired before the norm

The single frozen run **passed** in **2.076800 seconds** of outer-wrapper
time. It acquired a new non-Gaussian line from original G/J, used the full
value module to repair its geometric bound, and certified an original
minimum-three word. The isotropic comparison retained its predicted bank
decline. No old solver, checker, runner or archived witness was used.

This is a constructed arithmetic control, not a hard-family benchmark or
a proof of unrestricted quasi-polynomial SVP. The source, panel and all
outcomes are frozen. The [protocol](PROTOCOL.md) and
[three-agent source review](SOURCE_REVIEW.md) preceded the sole execution.

| Input | LLL row attempts | Full-value passes | Readout |
|---|---:|---:|---|
| Non-Gaussian marked metric, degree 4/rank 2, cap 2^22 | 8 | 4 | EXACT minimum 3; three saturated lines |
| Identity metric, same module/bank, cap 2 | 8 | 0 | UNKNOWN: no relation from this bank |

The second status describes this acquisition pipeline. The identity
lattice itself has the evident minimum one; no fallback was invoked to
replace the deliberate negative control.

## What was acquired

The solver receives only original G,J,cap and the universal local bank

    F=(x^2*y, x*y^2),    E=Q(zeta_8),    pi=1-zeta_8.

Neither initial column contains the new line. Four projective evaluations
acquire the complete E-valued module

    V={(u,v) in O_E^2 : u-v in pi*O_E}.

The image has ordinary index two. All 32 product-coordinate integrality
constraints acquire its full O_E-bilinear dual, without confusing it with
an ordinary trace dual. The exact local cubic Fock form supplies a
rational rank-eight trace Gram. LLL selects coefficients over E before
any relative norm is formed.

For the positive input, put r=sqrt(2), alpha=1+r, g=3+r, Q=2^60. Its
construction is q=av(g*(Q|x-alpha*y|^2+|y|^2)); these parameters are absent
from the solver's input and recognition logic. The first four LLL rows
all acquire the ray of xy(x-alpha*y). The selected coefficients in the
zeta power basis are

    c1=(1,-1,1,1)/2,    c2=(1,-1,-1,-1)/2.

Factoring the acquired polynomial gives x=0, y=0 and x=(1+sqrt(2))*y.
The third line is non-Gaussian and was absent from the original factor
dictionary {x,y}. Its discovery is not a supplied relation-space test.

## Arithmetic correction changes the answer

For each of all sixteen rows, the solver acquires both its coefficient
ideal C and exact value ideal J=c.V. It records both strict geometric
tests, not just successful rows. The four passing rows have

    score_coeff = (4096/3087)*(1+6/Q+1/Q^2)
                = 1.3268545513443473...,
    score_value = (2048/3087)*(1+6/Q+1/Q^2)
                = 0.6634272756721736....

Coefficient content alone fails. Full value normalization supplies the
extra factor pi, whose relative norm has squared modulus two, and passes.
For the selected row Norm_E(C)=1/2 and Norm_E(J)=1. The other three
passing rows have the same normalized scores despite different scalar
representatives. All sixteen coefficient-only tests failed; four full
value tests passed and twelve failed.

The four remaining positive-case rows have full scores about 1.5873e37.
In the isotropic case seven rows have full score 64/9, and one has 128/9.
Moreover this decline holds for EVERY nonzero coefficient combination:
the two energy-two words (1,1),(zeta_8,1) already generate V. It is not
inferred from LLL's failure to return a useful vector.

This before-norm operation is different from mixing the two already-taken
norm columns: on Gaussian source scalars the new norm has an x^3*y^3
term, absent from their span. It implements a small instance of the
[q-ordering joint-module theorem](../Q_ORDERING_JOINT_E_VALUE_MODULES.md),
using its projective four-point specialization. Newton interpolation,
full value-lattice acquisition and Gram-LLL are credited antecedents,
not new general mathematics.

## Original-coordinate certificate

The readout acquires each saturated line in the original eight-dimensional
module, verifies its action and Gram, and uses unary orbit-determinant
and energy-grid bounds. No child SVP enumeration is called.

| Child | Certified lower bound | Acquired basis-word energy |
|---|---:|---:|
| y=0 | 3Q = 3458764513820540928 | 3458764513820540928 |
| x=0 | 3050343582368125816 | 14987979559889010691 |
| x=(1+sqrt(2))*y | 3 | 3 |

The final child has determinant 49 and integer energy; 2^4<49 proves the
lower bound three. Both axis bounds exceed the cap. The solver acquired
the original-coordinate word

    (1,1,0,-1, 1,0,0,0),    q=3.

The independent checker verifies this directly against the sealed
original Gram. The coefficient LLL does not receive this word. The cap
2^22 causes no numerical-cap loop.

## Accounting and independent checks

Both reductions completed. The positive case used 53 LLL iterations,
25 swaps, 39 size reductions and 65 Gram-Schmidt recomputations. The
isotropic case used 12 iterations, 3 swaps, no size reductions and 4
recomputations. The checker independently replays all these operations,
rebuilding each Gram from the original coefficient form and current
integer transform.

Across both cases: 8 projective source points, 32 O-module generator
columns, 64 coefficient-integrality rows, 8 local kernel entries with 48
permanent terms, 16 candidate rows, 32 ideal acquisitions and 3 child
acquisitions. There are 25 immutable checkpoints: 14 positive and 11
isotropic. These counts describe the implemented operations; no native
HNF/SNF or rational-arithmetic operation count is invented.

The independent checker imports no producer or historical helper. It uses
Q(i)(sqrt(2)) arithmetic, diagonal-coordinate monomial contraction,
Smith indices plus inclusion for complete image lattices, independent
O-bilinear dual equality, and original-coordinate saturation. It also
checks 20 lower-simplex points, the entire 129-word isotropic ball, all
candidate integrality/zero claims on that ball, and three corruptions:
wrong value module, wrong kernel normalization and wrong line basis.
All three corruptions were rejected. Its complete
[record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/local-before-norm-acquisition/run/independent_results.json) is PASS.

Maximum recorded exact numeric bit lengths were 434 and 9. LLL itself
recorded maximum Gram numerator/denominator bit lengths 132 and 3,
and transform-entry lengths 2 and 1. The first numbers describe recorded
output data, not peak intermediate height or memory.

## Timing and artifact bindings

| Measurement | Seconds |
|---|---:|
| Constructor, including its numerical-library import | 0.290378333 |
| Constructor and pre-seal-publication bookkeeping | 0.292273042 |
| Producer internal total | 0.397906333 |
| Producer process, including startup | 0.813135375 |
| Independent checker internal | 0.695049291 |
| Checker process, including startup | 1.150809208 |
| Panel wrapper | 1.970735625 |
| Outer wrapper | 2.076799750 |

The outer time contains the producer, checker and panel times; they are
not added again. Adding the separately recorded prepublication seal
time gives 2.369072792 seconds. That sum excludes the seal interpreter's
own startup and final publication; the external tool observed 0.303036208
seconds for the entire seal process. All 15/20/40-second caps were
unreached. Every process exited zero; there were no timeouts, exceptions,
or orphan temporary files. Hard-timeout, incomplete-LLL and failed-child
branches remain unexercised.

All 13 sealed hashes remain unchanged. The initial inventory binds 31
files/1,763,123 bytes; the final inventory binds 38 files/1,772,417 bytes.
The prescribed mutable/outer omissions and later outer-log bindings are
explained in the protocol. A separate read-only hash/inventory review
passed without rerunning an arithmetic routine.

The auditor's [completed read-only postreview](INDEPENDENT_REVIEW.md)
also passes: all sealed hashes, inventories, checkpoints, process/log
bindings, displayed counts and timing scopes agree. It reran no
constructor, producer, checker, LLL reduction or ball reference.

* [Seal](../../../../code/research-audits/global-unconditional-audit-2026-12-06/local-before-norm-acquisition/freeze.json): `a44b1779b2d12367f1e5ba29b3d54b52a8fd63b2728c9a96b9b03d19be5999fd`
* [Input](../../../../code/research-audits/global-unconditional-audit-2026-12-06/local-before-norm-acquisition/panel.json): `81ddb5b6109b6a76d357691f4b6cfd871ab935593fcb21df996d22455260a666`
* [Producer](../../../../code/research-audits/global-unconditional-audit-2026-12-06/local-before-norm-acquisition/run/results.json): `660d60f355c0f934f8e41a0e4499f3cdafa8f2f6531c94d1ef4e5679f3239ae0`
* [Independent check](../../../../code/research-audits/global-unconditional-audit-2026-12-06/local-before-norm-acquisition/run/independent_results.json): `83dac95c166ef991aa096b59df4173d88375b08b9640fdc4ff394a22580fbd77`

The generic trace surrogate need not find a successful norm ray on other
metrics. This control does not implement arbitrary conductor/pseudo-HNF
acquisition, complete nonlinear coefficient optimization or general
polynomial zero-set readout. It provides no uniform capture or QP SVP
claim, and performs no quantum computation.
