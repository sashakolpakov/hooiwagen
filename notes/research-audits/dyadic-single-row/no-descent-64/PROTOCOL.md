# A blinded degree-64 class-descent control

Alexander Kolpakov

This protocol is frozen before generating the public presentation. This is a
finite, modest-minimum control, not a new family with growing normalized
minimum and not an unrestricted shortest-vector algorithm.

## Construction and public boundary

Use the existing exact ideal arithmetic in
`../half-class-coupling-replay/ideal_control.gp`. In
`R = Z[X]/(X^64 + 1)`, put `P_s = (257, X-s)` and

    I = (P_9 / P_200)^2 = U_F U_E.

Use PARI's fractional ideal HNF and its integral-basis-to-power-basis matrix
to obtain a rational coefficient-basis matrix `T`, with basis vectors in
columns. Do not reduce this basis. In the coefficient metric the native Gram
is `T^t T`. Multiplication by `X` has coefficient matrix `C`, with
`C e_j = e_(j+1)` for `j < 63` and `C e_63 = -e_0`.

The public file `input.json` has exactly the three keys `id`, `G`, and `J`.
Both matrices are arrays of integer rows. Its identifier is
`unitary-no-descent-64-seed-20261206006401`. It contains no coefficient basis,
prime/root metadata, transport, witness, target minimum, or reference shell.
The native basis, scrambling matrix and reference vectors belong exclusively
to `verification-only.json`. A solver must receive `input.json` alone.

## Fixed deterministic scramble

The seed is the decimal integer **20261206006401**. Start with the 64-by-64
integer identity matrix `S`. For `k = 0,...,511`, compute SHA-256 of the ASCII
string

    no-descent-64-v1|20261206006401|k

where `k` is written in ordinary decimal, without leading zeroes or a trailing
newline. Interpret digest bytes 0 through 7 and 8 through 15 as unsigned
big-endian integers. Set `i` to the first integer modulo 64, and set `j0` to
the second modulo 63. Set `j = j0` if `j0 < i`, otherwise `j = j0 + 1`.
Set `epsilon = +1` when digest byte 16 is even, and `-1` otherwise. Replace
column `j` of `S` by itself plus `epsilon` times column `i`. All indices are
zero-based. Every step is integral unimodular with determinant one.

The public physical basis is `B = T S`. Output

    G = B^t B,       J = B^(-1) C B.

The rule does not consult matrix energies, reference vectors, or any search
outcome. Generate exactly one presentation. Do not run LLL, SVP, `qfminim`,
or tune the scramble in response to the generated matrices.

## Validation and recorded evidence

Use exact arithmetic to check that `G` is symmetric positive definite and
integral, `det(G)=1`, `J` is integral, `J^64=-I`, and `J^t G J=G`.
Check `det(S)=1`, the basis transport, and the induced scalar action.
Positive definiteness follows from `G=B^t B` and the nonsingularity of `B`;
also record this exact factorization rather than a floating-point test.

Transport the two already published reference polynomials

    -1 + X^6 - X^21 - X^53,
    -1 + X^7 + X^30 - X^40

into public integer coordinates. Check membership and squared energy, and
form their complete signed scalar orbits. Check all transported words and
their distinctness. Completeness and exclusion of lower energies are taken
from the archived exhaustive proof and output in
`../half-class-coupling-replay/{RESULTS.md,check.cpp,check.out}`; do not rerun
that search or imply that transporting witnesses independently proves the
lower bound.

Document the three-involution proof excluding proper-subfield descent up to
a scalar ideal-class change. Distinguish this from arbitrary unmarked
orthogonal decomposition and from computational hardness.

Before generation, record the protocol hash and hashes of the existing
construction/completeness sources in `freeze.json`. Record producer source
hashes, software versions, every final artifact hash and validation results
in `manifest.json` (excluding its own hash to avoid circularity). A final
`SHA256SUMS` also hashes the manifest. Preserve the archived reference files
unchanged. No manuscript or published release file is edited.
