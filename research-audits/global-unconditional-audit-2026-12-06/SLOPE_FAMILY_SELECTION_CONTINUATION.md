# From compact tensor corrections to whole-family relation selection

The preceding [tensor and Gram continuation](GAUSSIAN_TENSOR_AND_HIGH_DEGREE_CONTINUATION.md)
made concrete progress through new proofs, implementations and independent
checks. This continuation addresses selection of useful relations. The
unrestricted, unconditional quasipolynomial exact-SVP goal remains incomplete.

## Search all slopes in a small parameter space

The [new slope-family operation](GLOBAL_SLOPE_RELATION_SEARCH.md) searches an
entire two-real-parameter family inside an acquired rational equation space.
On a unary input, take two rational module coordinates over the half field
E=F(i), with m=[F:Q], and form

    P_(a,b)(z)=product_sigma |sigma(z1)-(a+i*b)*sigma(z2)|^2.

Parameters are common across embeddings, rather than conjugated as field
coefficients. Rational-grid interpolation acquires this whole family with
polynomially many norm columns. It does not increase the separately limited
number of integer profile observables. Exact kernels and their circle/sector
corrections remain available.

Membership in the equation space becomes polynomial equations in a,b.
Exact real-algebraic sampling either proves that this family has no member
in the space or acquires one. This searches all combinations in the family,
including favorable combinations absent from a supplied basis of equations.
The point at infinity is checked separately.

Every algebraic sample has exact readout. A nonzero E-word with P_(a,b)=0
forces a+i*b into E. Failure of field membership therefore excludes every
nonzero rational candidate. On success, all candidates lie in at most m
explicit conjugate E-lines. Integer kernels acquire actual lattice children
and their original coordinates.

The [product and higher-rank extension](ADAPTIVE_NORM_BANK_ACQUISITION.md)
searches s factors with 2s(R-1) real parameters at current field rank R and
acquires at most ms proper field subspaces. Outside-field parameters require
coefficient descent at higher rank; they no longer imply emptiness. Singly
exponential real sampling, a joint sample field and all interpolation costs
are charged. With sR and the integer-observable count polylogarithmic in the
conductor degree, the operation has quasipolynomial dimension cost and
polynomial dependence on written coefficient height.

## Use existing isolation and control every child

[INVARIANT_SEARCH_TO_VALUE](../../INVARIANT_SEARCH_TO_VALUE.md) already gives
a deterministic input-only positional perturbation. It preserves an original
minimum and confines all perturbed minima to one field-Hermitian matrix,
hence one field line. Construction needs no value oracle; the source's
oracle decodes the unknown matrix.

After restricting to the half field, one slope-family member therefore
vanishes on every perturbed minimum. There is no unknown large bank needed
to cover that isolated minimum set. But a polynomial in the true minimum
vanishing ideal need not belong to the equations obtained from a compact
relaxed PSD face. The new search removes basis-dependent recognition within
the family; it does not prove this missing capture statement.

The integration note refreshes every child in the original metric and
energy cap. Exact LLL either bounds its basis or finds a final coordinate
that every affordable word must avoid. Intersect that prefix with all scalar
rotations to obtain an invariant core. It preserves every affordable word
and strictly reduces field rank. Repetition either discards the child or
gives bounded original-coordinate heights. Wrong branches are included.

Reduce rank at the same field until it is one, then halve the field and
reduce rank two again. A path has at most r-1+log2(n) successful cut stages
and rank at most max(r,2). These scheduling and height bounds do not ensure
that a useful relation appears at an unresolved profile.

## Challenge the face-acquisition step

The root asked whether larger shifts or tensor degree could force every
actual minimum onto a useful boundary with only a few linear norm-value
observables. The [basic-profile classification](BASIC_LINEAR_NORM_PROFILE_BOUNDARY.md)
answers that particular question. Its zero-reference supports vanish only
at an input-computable linear space of dimension bounded by the number of
those observables. Scalar rotations span a larger space at growing conductor,
so some actual minimum stays interior at the true threshold.

This does not cover quadratic norm aggregates, other compact corrections or
tensor certificates generally. It does not preclude an emptiness certificate
strictly below the minimum. It identifies a part of the current construction
that must change to force a descent face.

The [independent selection audit](NORM_RELATION_SELECTION_AUDIT.md) also gives
a PSD boundary with an actual minimum whose zero set contains infinitely
many rational field lines: square a difference of two field norms. Thus
positive semidefiniteness alone does not force a useful factorization.

The remaining task is to acquire mixed integer observables or compact
corrections that always yield exclusion, a verified word, or a useful
captured relation at affordable total cost. The tensor constructions remain
active; these restricted failures are not degree or proof-size lower bounds.

## Frozen finite selection control

The [single frozen selector run](slope-family-selector/README.md) passed in
2.935153 seconds, including its independent checker. Fixture construction
and hashing took a separate 1.984596 seconds. Its 25 rational interpolation
columns over Q(zeta_8) have rank nine. From two mixed rational relations,
the selector acquired b=0, a^2=2 and decoded two genuine E-lines, without
receiving the expected slope.

This escapes more than a badly chosen relation basis. In the main
two-dimensional relation space, the coefficient-tensor pencil has determinant
2u^2-v^2. No nonzero rational combination is pure, but the algebraic
common-parameter family contains the needed relations. The independent
checker verifies this determinant, both directions of the polynomial-ideal
certificates, algebraic samples, field coordinates and saturated line bases.
Its complete energy-three ball has 577 words; the main relation zero set
has 17, exactly covered by the two lines. Three corruptions are rejected.

The zero-relation-space control finds no family member while leaving all
577 words eligible. That decline is not an emptiness proof. The infinity
control is also retained. The relation spaces in every case are supplied
fixtures, not acquired from compact lattice profiles, and the executable
handles only its stated fixed-degree triangular cases. This is a checked
selection/readout operation, not the missing global relation-capture step.

The [independent review](slope-family-selector/INDEPENDENT_REVIEW.md)
verifies all nine frozen hashes and saved-result bindings without rerunning
any source. No earlier benchmark was rerun for this continuation.
