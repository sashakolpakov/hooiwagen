# Unary restriction and trace-square acquisition

Design only, 2026-12-07. No fixture construction, arithmetic probe,
producer, or checker has run. Limits and implementation remain subject
to source review before a separate seal and single run. Earlier frozen
records are preserved.

## Question and antecedents

Can an input-derived polynomial bank on an index-two restriction acquire
a proper subfield-line cover for a unary input that the existing sparse
spectral-factor recognizer leaves unresolved?

The proposed operation acquires coefficients of partial trace squares
before an outer norm. It combines existing
[small Galois-block acquisition](../SMALL_GALOIS_BLOCK_VALUE_MODULES.md),
[joint field-valued modules](../Q_ORDERING_JOINT_E_VALUE_MODULES.md),
[quadratic value acquisition](../INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md),
and the full-image/LLL/strict-norm mechanisms of the
[local-before-norm control](../local-before-norm-acquisition/PROTOCOL.md).
That constructed rank-two success does not imply uniform unary capture.
The proposed primary input was unresolved before choosing this operation.

The obvious cubic bank `(x^2*y,x*y^2)` is unsuitable here. Original
scalar rotation acts irreducibly on its two directions over the
subfield. A certified cubic relation and its rotated relation force
`xy=0`, privileging the coordinate axes. The replacement below is
covariant and permits nonaxis line pairs.

## Proposed fixed inputs

The solver receives only `id`, original integral `G,J`, and a cap. It
receives no prior witness, canonical ideal basis, profile, spectral
factor, class label, target slope, expected minimum, or family recognizer.

1. Primary: copy `saved-unary-4` from the immutable
   [sparse unary panel](../../../../code/research-audits/global-unconditional-audit-2026-12-06/sparse-factor-unary-theta/panel.json), cap `6`.
   This degree-eight input was declined because its least written
   diagonal `7` exceeds the old spectral budget `3`. The new solver
   verifies its own basis witness and determinant/energy-grid lower
   bound; the expected interval `[6,7]` is not supplied.
2. Proposed higher-degree control: copy only `G,J` of `saved-unary-6`
   from that panel and construct `G_new=G*(3I+J+J^(-1))`. This is an
   integral positive metric on the same nonprincipal degree-32 module,
   since the extra scalar eigenvalues are `3+2cos(theta)>1`.
   The module-class provenance is the
   [ordinary order-17 ideal certificate](../EXPLICIT_DEGREE32_DESCENT_OBSTRUCTION.md),
   together with the original child/input bindings. Changing the metric
   does not change this module; no canonical metric is claimed afterward.
   The solver computes its basis incumbent `U`, energy grid `g`, and
   cap `g*floor((U-1)/g)`. No success is predicted. Inclusion requires
   a reviewed bounded degree-16 field/readout implementation.

Source acquisition costs and hashes are inherited separately, never
called a cold replay. Exact process records, not rounded README times,
will supply those bindings. No old runner, solver, or checker is run.
The saved panel currently records source-case envelopes
`0.24236766691319644s` and `1.7623587499838322s`, respectively; the
new constructor must bind these to the actual saved process records.

## Input-uniform rational chart

For original degree `n`, put `d=n/2`, `E=Q(zeta)`, `F=Q(w)`, and
`w=zeta^2`. Validate positive definite integral `G`, integral `J`,
`J^n=-I`, and `J^T G J=G`. Irreducibility of `X^n+1` implies that
every nonzero original word is cyclic in ordinary dimension `n`.
Use the fixed word `v=e_0` and

    T=[v,J^2 v,...,J^(n-2) v | Jv,J^3 v,...,J^(n-1) v].

Verify invertibility exactly. No unimodularity is assumed: the source
is the full fractional module `T^(-1) Z^n`, not `O_F^2`. Original
rotation acts by `(x,y)->(w*y,x)`. Recover the `F`-Hermitian metric
from `T^T G T` with normalized trace convention and verify every Gram
entry. There is no free-module, principal-ideal, or extension gate.

The new bank is

    S=x^2+w*y^2,  P=x*y,  f=a*S+b*P.

It has scalar character `w`: both entries acquire that factor under
original rotation. It is the full space of partial trace squares,
because

    Tr_(E/F)((a0+zeta*a1)*(x+zeta*y)^2)=2*a0*S+4*w*a1*P.

Changing the cyclic seed multiplies the physical field variable by a
nonzero scalar and therefore gives the same full polynomial space.
Trying all cyclic charts is unnecessary for completeness of this bank.
The selected coefficient lattice basis and LLL output are not claimed
canonical or complete as a shortest-polynomial search.

## Complete value module and coefficient acquisition

Map every original basis word and every pair sum through `T^(-1)`.
There are `n(n+1)/2` such words: `36` at degree eight and `528` at
degree 32. Their bank values generate the exact `O_F`-value module
`V`, by homogeneous quadratic polarization. Indeed every quadratic
value at an integer combination is an integer combination of these
values. Conversely every listed value is an actual source value.

Multiply by all `d` powers of `w`. This gives `144` and `8448`
ordinary generating columns, respectively, in dimension `2d=n`.
Clear a common rational denominator and acquire the full image by
integer HNF, without saturating it. A fixed batch size `128` bounds
the working generator matrix by `n` retained columns plus one batch.
All generated columns, batch results and counts remain verifiable.

Acquire the `O_F`-BILINEAR dual `Lambda={c:c.V subset O_F}` by
enforcing every coefficient of every product. Do not substitute the
ordinary integer dual or silently omit its codifferent. There are
`n*d` rational constraints on `n` ordinary coefficient coordinates.

For the recovered Hermitian matrix `H`, use the exact local degree-two
Fock kernel: two-factor permanent contraction divided by `2!`, with
dual covariance `H^(-T)`. Transform the monomial bank
`(x^2,xy,y^2)` to `(S,P)`. Its trace gives a positive rational rank-`n`
Gram on `Lambda`. Run one bounded exact Gram-LLL and verify its
unimodular basis transform. A verified partial basis is usable but is
never reported as reduced. Test ALL `n` output rows, preserving every
failed test and every operation/time budget exit.

For each row `c=(a,b)`, acquire its full fractional image ideal
`J_f=c.V` by rational HNF. With `m=[F:Q(i)]=n/4`, the strict test is

    Norm_(F+/Q)(kappa(c))*B^(2m) / Norm_(F/Q)(J_f) < 1.

The denominator is the absolute ideal norm, already the squared
modulus of the relative Gaussian ideal divisor. It is not squared
again. Local Fock bounds and embedding AM-GM bound the squared
relative norm by the numerator before division; polynomial continuity
and source-module CRT give the exact norm-value divisor. Passing
therefore proves `f=0` for every original through-cap word.

No passing row means UNKNOWN, never a no-relation theorem. Two
`F`-independent passing rows give `S=P=0`, hence exclude every nonzero
through-cap word. Otherwise choose the first passing ray for the
complete projective readout below. Bank acquisition and geometric
success remain separate recorded stages.

## Complete quadratic readout and fractional intersections

For `a=0`, the possible nonzero words lie on the two axes. For `a!=0`,
infinity is not a root, and finite slopes solve

    beta^2+(b/a)*beta+w=0.

An exact nonsquare discriminant proves that no nonzero `F`-rational
word remains. Both roots, when present, must be retained; original
rotation exchanges their lines. No isolated-minimum assumption removes
one of them.

Use a complete dyadic-tower square-root routine, not a factor oracle.
At `F_d=F_(d/2)(zeta)`, `zeta^2=w`, write `Delta=A+B*zeta`.
If `B!=0`, recursively find both signs of every square root `t` of
`A^2-w*B^2`; for each, find both roots `u` of `(A+t)/2`, put
`v=B/(2u)`, and verify `(u+v*zeta)^2=Delta`. A successful `u` is
nonzero. If `B=0`, test lower-field squares of `A` and `A/w`, the
latter giving pure-`zeta` roots. Treat zero separately and deduplicate.
The Gaussian-rational base uses exact rational square/norm tests.
For `A+iB`, a necessary rational square root of `A^2+B^2` gives the
half sums for the squared real and imaginary parts; test the rational
squares and signs and verify the final square. Pure real and zero
branches are explicit.
There are at most three smaller-field calls per level and at most two
returned roots; every branch and its coefficient heights are charged.
The bound on recursive calls is polynomial in the field degree, not
a numerical residue scan.

For a finite root, set `M=T*[M_beta;I_d]`. The correct parameter
lattice is ALL `y in Q^d` such that `M*y in Z^n`. Do not add `I_d`
constraints forcing `y` integral. If `D*M` is integral and `W` is a
column HNF basis of `D*M^T Z^n`, then

    p=D*W^(-T),  B_child=M*p.

This yields the saturated original integer intersection. Infinity uses
`M=T[:,0:d]` and the same construction. Verify integrality, primitivity,
original marking transport, child Gram and original energies exactly.

Each child first supplies a basis incumbent, energy grid, and unary
orbit-determinant lower bound. For the primary case only, real rank
four permits a separately bounded exact rational Gram search on each
acquired child; all work and incomplete frontiers are retained. No
original rank-eight exhaustive fallback is part of this operation.
For the degree-32 control, the proposed fixed readout stops at exact
rank-16 child acquisition plus determinant/grid bounds and basis words.
Unresolved children remain UNKNOWN; no generic unary solver is hidden.

If the primary original lower bound is `6`, a verified child word of
energy `6` proves exact `6`. A cover through cap `6` with every child
lower bound at least `7` proves exact `7` using the original basis
witness. Merely acquiring lines proves neither outcome. All retained
child bounds are compared against the final original-coordinate
incumbent after any improvement.

## Proposed finite resources and independent controls

These limits are design proposals, not a sealed protocol: `30s` for
each of two producer cases, `90s` for the independent checker, and
`155s` for the common-group outer wrapper. All process startup and
case preparation are inside those limits. Fixture copying/construction
and sealing are separately timed. LLL has a fixed `20,000` processed
iteration limit; no adaptive bank, cap, or chart retries are allowed.
HNF acquisition uses the fixed `128`-column batches described above.
The implementation must report actual peak retained matrix dimensions;
recorded output bit lengths are not called peak arithmetic memory.

The primary child search, if required, has a fixed combined `5s` and
`100,000` node allowance within its producer budget. Exact rational
square completion and integer-square-root intervals give a replayable
tree. A budget stop retains verified words and bounds and cannot claim
complete exclusion. The higher-degree child search is deliberately
absent. Whether these bounds are practical is an experimental question,
not a predeclared success prediction.

The independent checker will import neither producer nor historical
checker code. It will:

- Bind copied original inputs and the exact metric perturbation;
  reconstruct `T`, `T^(-1)`, the complete original Gram and action.
- Independently expand all quadratic value polynomials in original
  integer coordinates. Verify full value-module equality by generator
  inclusion and index, and all bilinear-dual coefficient constraints.
- Derive the local kernel through a distinct exact diagonal-coordinate
  contraction, verify the trace transport, and replay all completed
  LLL steps or validate the declared partial prefix.
- Verify every fractional ideal, strict score, failed test, square-root
  branch and all projective roots. In degree four use the explicit
  `Q(i)(sqrt(2))` formula as a separate arithmetic representation.
- Check each original integer child by rational-kernel membership and
  Smith primitivity, then every action, Gram, bound, witness and any
  complete rank-four tree. No archived minimum is a reference oracle.
- Reject corrupted value content, a missing nonaxis root, and an
  incorrectly integral-restricted parameter lattice.

Exactly four separate algebraic controls: `M=[2I_4;0]` must recover
parameters `(1/2)Z^4`; `(t-1)(t-w)` must return both nonaxis roots
`1,w`; `w=zeta_8` must be rejected as a square; and the ordinary
rank-four Gram with blocks `[[5,4],[4,5]]`, `[[3,1],[1,3]]` must
return minimum `2` from diagonal incumbent `3`. An independent
`81`-point box `{-1,0,1}^4` is complete through `3` by inverse-Gram
diagonal bounds. These supply no relation or witness to either main
solver. All control work is charged.

Both paired child lines remain in the cover. Verify the integer
unimodular map induced by original rotation `J` between their acquired
bases. A costly child search is then needed only for the first line;
transport its result through the checked isometry. This credits the
earlier expanded-conductor subline readout and does not assume
minimum isolation or splitting of every minimum.

## What remains unproved

The design makes the degree-eight frontend input-uniform: it has no
chart or module-freeness recognition failure. It does not make relation
capture uniform. No theorem ensures a sufficiently short element in
this coefficient lattice, an LLL-found passing relation, or successful
child bounds on every unary metric. Positive results would be finite
new certificates for a previously unresolved unary input or a new
full-conductor metric; declines and partial dimension reductions are
equally retained. This is not a quantum algorithm, a generic unary
optimizer, or a proof of the requested unrestricted QP SVP result.

## Static review status

Root supplied and reviewed the fractional cyclic-chart construction
and the exact degree-four discriminant method. The proof auditor
confirmed quadratic value acquisition, scalar covariance, complete
projective readout, the unrestricted rational-parameter HNF formula,
and the all-dyadic square-root recursion (including both signs).
No implementation source review or execution authorization is implied
by this design status.
