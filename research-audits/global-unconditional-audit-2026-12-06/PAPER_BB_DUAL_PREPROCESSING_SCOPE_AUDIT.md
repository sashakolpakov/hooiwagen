# Theorem B(b): input, dual, runtime and output scope

This is an unsealed source audit. It records a read of the pinned paper,
the formal statement, and its proof export. No theorem build, solver,
checker, fixture or quantum algorithm was run for this audit. Reading the
PDF used text extraction and a file hash; no lattice computation occurred.

## Sources checked

The upstream source is pinned at commit
`487d55985d80f85f6b749248c513ec43eae38336`:

- [Primary PDF](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf),
  directly read at printed/PDF pages 43, 46, 63–64 and 85.
- [Local PDF](../../research_sources/formal-math/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf).
  Its SHA-256 is
  `7b71950d47bea41760b3e32908c7f90f470074d2d8e289c5daec01c139559b22`,
  matching the recorded [source manifest](../../research_sources/UPSTREAM_SOURCE.json).
- [Input, time and zero-error definitions](../../research_sources/formal-math/lattices/PaperDefs/P01/Notions.lean),
  lines 33–56 and 136–142.
- [Factor, spanning output and Theorem B(b)](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean),
  lines 63–76 and 423–433.
- [Proof export](../../research_sources/formal-math/lattices/proof/QL/Papers/P01/Modules.lean),
  lines 27–43.

The browser exposed the pinned GitHub PDF page but did not extract its raw
PDF. The local pinned PDF was therefore read directly. This is not a fresh
audit of every proof dependency. The existing
[published audit record](../../research_sources/published_audit.json)
reports local Lean kernel/axiom checks and explicitly records that an
independent Comparator/nanoda replay was not performed. Those prior checks
were not repeated here.

## Exact guarantee and input scope

Let `n` be a power of two, let `k >= 1` be the module rank, and put `N=kn`.
Theorem B(b), p.63, returns `N` real-linearly independent vectors of the
lattice, in its written integer coordinates, with

    ||d_j|| <= Phi_N nd_j(L) <= Phi_N lambda_j(L),
    Phi_N = (sqrt(N)+7)^2/(2*pi),                 1 <= j <= N.

These are length bounds, not squared-energy bounds. Since
`sqrt(N)+7 <= 8sqrt(N)` and `pi>3`, one has
`Phi_N <= 32N/pi < 11N`.

Definition 9.3, p.43, and `ModuleLattice` require a rational positive
definite Gram matrix `G` and an integral matrix `J` satisfying
`J^T G J=G` and `J^n=-I`. The input is a **Z-basis** Gram matrix together
with this action. It does not require a free module over the cyclotomic
ring, a principal ideal, a canonical coefficient metric, or semistability.
Thus arbitrary nonfree dyadic modules with rational invariant metrics are
within scope. Other number fields or a non-isometric marking are not
covered by this particular theorem.

The output spans over R (and over Q), but need not generate the entire
integer lattice. Any finite-index completion or full-generator bound is
additional work, not part of B(b).

## Dual application

In the Euclidean dual basis the input is

    G_dual=G^-1,                 J_dual=J^-T.

The action is integral because `J^-1=-J^(n-1)`. Inverting the isometry
identity gives `J_dual^T G_dual J_dual=G_dual`, and
`J_dual^n=-I`. Ring degree and module rank are unchanged. The paper itself
states closure under duals on p.43 and polynomial-time dual construction
on p.63 (Lemma C.1).

Rational inversion has polynomial written-bit cost. Rational metrics are
already allowed, so no integral rescaling is necessary. If a positive
common denominator multiplies `G_dual`, both lengths and successive
minima scale by its square root and the approximation guarantee rescales
unchanged. A returned integer dual-coordinate vector `d` represents
`G^-1 d` in the original primal coordinates; its pairing with an original
integer coordinate word `x` is `d^T x`.

## Runtime and failure semantics

Theorem B(b) uses auxiliary rank parameter `k+1`. With an absolute
constant `C`, its bound has the form

    m_*=(2n)^(C(k+1)^2) * 2^(C(k+1)^4),
    time <= 2^(C log^2(m_*)) * beta^C.

Logarithm-base conventions are absorbed in the constants. For fixed small
`k` this is `exp(O_k(log^2 n))*beta^O(1)`. More generally polylogarithmic
`k` still gives quasipolynomial dependence on `n`. Crucially the exponent
on the written input length is an absolute constant. Polynomial-bit dual
construction preserves fixed-polynomial dependence on the original input
length.

Definition 9.8, p.46, and `SolvesWithZeroError` state that every execution
halts within its time/qubit bound and returns either a correct output or
failure, with failure probability at most `1/2`. Independent repetition
`ceil(log_2(1/epsilon))` times reduces total failure to at most `epsilon`.
Repeating until success has at most two calls in expectation.

The printed statement says “Assume (Sampler)”; p.64 discharges that
hypothesis by Corollary 1.5. The
[formalization departures](../../research_sources/formal-math/lattices/docs/departures.md)
state this explicitly, and the proved `theorem_Bb` has no sampler oracle
as an unproved premise.

This validates approximate independent-vector preprocessing. It is not
exact SVP, a practical quantum execution, a full-dual-generation theorem,
or a minimum readout algorithm for a subsequent compact certificate.
