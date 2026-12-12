# A degree-64 unary control without proper-subfield class ancestry

Alexander Kolpakov

`input.json` is one integral marked unary lattice in a frozen scrambled basis.
It contains only `id`, `G`, and `J`. Give only this file to a proposed solver.
The determinant scale is one and the certified squared minimum is four, with
256 signed shortest vectors. This is a modest-minimum control, not a new
high-minimum family or a hardness result.

The protocol fixes seed **20261206006401** and 512 SHA-256-selected integral
column shears before generating the presentation. `freeze.json` records the
protocol and reference-source hashes. `manifest.json` records the producer
versions, final hashes and exact validation. No reduction, SVP routine or
`qfminim` is called. The construction and scramble do not inspect vector
energies. `verification-only.json` contains the coefficient basis, transport
and complete reference shell; it is not solver input.

## Why the minimum and the input checks are exact

Put `R=Z[X]/(X^64+1)` and `P_s=(257,X-s)`. The native fractional ideal is

    I = (P_9/P_200)^2 = U_F U_E.

On the four primes with roots `(9,248,200,57)`, the valuation vectors of
`U_F` and `U_E` are respectively `(1,1,-1,-1)` and `(1,-1,-1,1)`. There
are no other nonzero valuations. Both are unitary: `U*bar(U)=R`. The
coefficient norm therefore gives an integral unimodular lattice.

The archived exhaustive computation in
[the degree-64 coupling replay](../half-class-coupling-replay/RESULTS.md)
has theta coefficients `1,0,0,0,256` through squared energy four for `I`.
Its integer enumeration covers every fractional denominator coset, with
exact membership tests at the positive primes. Its complete shell consists
of the two signed scalar orbits of

    -1 + X^6 - X^21 - X^53,
    -1 + X^7 + X^30 - X^40.

This package transports all 256 words into the public basis and checks their
integral coordinates, distinctness, orbit action and energy. The lower bound
and completeness are inherited from that frozen archival computation; witness
transport is not presented as an independent minimum search.

If `T` is the native rational column basis and `S` the prescribed integral
unimodular scramble, put `B=T*S`. The producer verifies exactly
`G=B^t B`, `det(G)=1`, `J=B^(-1) C B`, `J^64=-I`, and `J^t G J=G`.
The nonsingular rational factorization `G=B^t B` certifies positive
definiteness. `C` is multiplication by `X` in the coefficient basis.

## Three involutions exclude every proper-subfield ideal-class descent

Here descent means that there exist a proper subfield `D` of
`K=Q(zeta_128)`, a fractional ideal `A` of its full integer ring, and a
nonzero scalar `c` in `K` such that `I=c*(A R)`. We exclude this even before
asking for metric compatibility. In particular it excludes scalar-compatible
isometric descent to an ideal over a proper subfield. It does not assert that
every possible unmarked ordinary orthogonal decomposition is excluded.

Use additive ideal-class notation `a=[U_F]`, `b=[U_E]`, so `[I]=a+b`.
Two arithmetic facts for dyadic cyclotomic fields are used here: the subgroup
`(1-conjugation)Cl(K)` has odd order, and a principal unitary fractional
ideal has a generator of absolute square one. Their precise role and
normalization are explained in
[the half-field audit](../DETERMINISTIC_HALF_FIELD_FACTORS_AUDIT.md).
All classes in this paragraph lie in that odd-order subgroup, since each
unitary ideal is the quotient of its integral positive part by its conjugate.

The archived minima of `U_F`, `U_E`, and `I` are respectively 3, 5, and 4.
Each of `a`, `b`, and `a+b` is nonzero: if one ideal were principal, its
norm-one generator would make its canonical lattice isometric to `R`, whose
minimum is one. In the odd-order subgroup, doubling any of these nonzero
classes remains nonzero.

The three nonidentity involutions of
`Gal(K/Q)=(Z/128Z)^*`, a group isomorphic to `C_2 x C_32`, are

    tau: X -> -X,       kappa: X -> -X^(-1),       j: X -> X^(-1).

The displayed prime valuations give literal ideal identities, hence

    tau(a)=a,      tau(b)=-b,
    kappa(a)=-a,   kappa(b)=b,
    j(a)=-a,       j(b)=-b.

Consequently their differences from `[I]` are respectively `-2b`, `-2a`,
and `-2(a+b)`, all nonzero. No involution fixes `[I]`. Every nontrivial
subgroup of a finite 2-group contains a nonidentity involution. Therefore
the stabilizer of `[I]` in the full Galois group is trivial.

For any proper subfield `D`, the nontrivial subgroup `Gal(K/D)` fixes the
class of every extended ideal `A R`. It would therefore fix `[I]` if the
asserted scalar descent existed. This contradicts trivial stabilizer.

This distinction matters for the individual factors: `U_F` actually extends
from the standard half-field `Q(X^2)`, whereas `U_E` actually extends from
the nonstandard CM half-field `Q(X-X^(-1))`. Although `U_E` rejects standard
half-field class descent, that alone would not exclude its nonstandard
ancestry. The product argument excludes both, and every other proper field.

## Reproduction and boundaries

From the repository root:

```text
python3 -B research-audits/dyadic-single-row/no-descent-64/produce.py
```

From this directory, `shasum -a 256 -c SHA256SUMS` checks the packaged bytes.
The producer requires PARI/GP and python-flint. It checks the frozen reference
hashes before constructing the input. Reproduction changes the timestamp in
the manifest; the public input and verification data are deterministic.

No ordinary-reduction baseline or new solver outcome is included. A later
experiment should freeze its rule and budget before reading the verification
file. The class-descent obstruction does not exclude algorithms using the
full written Gram and marking, and it gives no computational lower bound.
