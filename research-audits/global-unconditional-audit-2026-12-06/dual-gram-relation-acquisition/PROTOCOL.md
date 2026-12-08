# Frozen protocol: input-only quartic relation acquisition

Status before sealing: source review pending; no constructor, solver, or
checker arithmetic has run. The one permitted run is `run_once.py` after the
source and independent-checker reviews and `freeze.py` have completed.

The mathematical design and all four fixtures are fixed in
[PROPOSAL.md](PROPOSAL.md). The input JSON contains **only** `id,gram,action,cap`
for each case. Neither solver nor selector reads `provenance.json`. In fixed
order the cases are native algebraic anisotropy at cap 1, its prescribed dense
chart transport at cap 1, archived dense degree-four modulus-four graph at
cap 5, and the isotropic decline at cap 4. No case, grid, degree, scale, visit
order, cap, or seed is selected from observed results. There is no RNG.

## Precisely priced algorithm

Use the first two independent standard-vector scalar orbits for the rational
field chart; record every tested second vector. Expand the 25 norm columns on
the grid `0..4` squared into all 330 degree-four physical monomials. For each
column clear its coefficient denominators and divide by the gcd of its integer
coefficients. Save this **proved coefficient-integral** multiplier; it need
not be an integer. This primitive normalization does not infer arbitrary
integer-valued divisors.

Acquire the full integer image by HNF with an explicit unimodular 25-by-25
transform and all zero-column identities. Compute the balanced kernel by
exact field norm, then obtain canonical and global-circle comparisons by
scalars `32/3` and `4`. These are alternative norm bounds on the same columns.
They do not require alternative LLL runs.

Run exact rational row-Gram LLL with `delta=3/4`, nearest-integer ties rounded
up, descending size-reduction index, and at most **20,000 main iterations**.
Count iterations, swaps, size reductions, and full Gram--Schmidt
recomputations. Record maximum written Gram numerator/denominator bits and
transformation-entry bits after every update. A step limit returns the valid
current basis with incomplete LLL status; any strict norm certificates it
already yields remain valid. No approximation assumption enters acceptance.

Examine every returned nonzero basis vector. Certify a relation only when its
exact squared norm satisfies `kappa*B^4<1`. Save its integer lift, polynomial
coefficients, all three norms and all three booleans. For each reference,
search the complete common-parameter family within the resulting relation
span. Cache identical relation-index lists, so repeated modes refer to the
same selector record and do not double-count selector work.

The bounded radial-quartic SOS procedure and its three coefficient-derived
candidate rules are fixed in the proposal. Duplicate constants are attempted
once, in diagonal-one, diagonal-two, least-eigenvalue order. Every attempted
constant, failed PSD check, accepted identity and positive rational square
weight is retained. Replacement is explicitly a real-zero equivalence.
Subsequent polynomial-ideal certificates concern the replaced equations.
The inherited finite selector retains its degree-four multiplier/root limits
and reports unsupported cases as incomplete. Exact coefficient-field
membership is checked for the samples it handles. Lines are intersected with
the original lattice; physical bases and child actions/Grams are saved.

One special exact readout is allowed before algebraic sampling: if all image
directions have certified zero value, `P_00=P_10=0` forces `z1=z2=0`, hence no
nonzero through-cap word exists. This is not a positive-dimensional sampling
claim. No child SVP solver, adaptive centers, extra columns, higher-degree
retry, or repeated benchmark is part of this protocol.

## Limits, record layout and failure behavior

Each case has a hard **20-second** subprocess cap. The independent checker
has a hard **35-second** cap. The aggregate process group, including imports,
four attempts, artifact serialization and checking, has a hard **120-second**
cap. Fixture construction and hashing are recorded separately by `freeze.py`.
No arithmetic timing is subtracted from the wall caps. The per-case workers
spawn no descendants; the aggregate timeout kills its entire process group.

`run/case_i.json` stores each completed or caught-failure case.
`run/case_records.jsonl` is appended after every attempt; `run/results.json`
binds completed attempts to the input panel. Individual stdout/stderr, process
status, time and cap are retained. `run/independent_results.json` contains the
independent verification. `run/summary.json` separates verification status
from scientific failures/timeouts; any worker error, required-check failure
or timeout makes the aggregate command nonzero. Unsupported family selection
is an ordinary recorded mathematical decline, not a process error. Exclusive
creation of `run/` prevents accidental repetition or overwrite.

The new source freeze includes the archived finite-selector source and its
independent checker's exact-utility source as read-only dependencies. Their
old mains and frozen results are never executed or changed.

## Validation and interpretation

The independent checker imports no constructor or solver. It rebuilds
physical quartics, compares the field-norm kernel with ambient inverse-Gram
four-linear-factor contractions, verifies the full image lattice and LLL,
checks all strict inequalities and all real/ideal/readout certificates, and
rejects corrupted norm/lift/selection records. Small complete physical balls
test the archived graph and isotropic controls; no large-height coordinate
box is enumerated. Isometric transport and explicit one-energy witnesses are
checked from verifier-only provenance.

The native acquisition margin and isotropic impossibility floor are predicted
before execution. Dense-chart transport and dense-graph success remain open
outcomes. Any returned cover retains every through-cap word because all its
relations were certified from `G,J,B`; failure to acquire a cover proves no
global obstruction. Success on fixed degree four is a practical acquisition
primitive, not the unrestricted quasipolynomial lattice algorithm.
