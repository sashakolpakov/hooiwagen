The repository is a research snapshot. Exact Python replays, Lean source
proofs and saved audits have different scopes; none establishes the full
quasipolynomial exact-SVP objective.

The following replays use Python 3.10+ and the standard library:

```sh
python3 experiments/tensor_quantum_split.py
python3 experiments/tensor_etale.py
python3 experiments/profile_cover_probe.py --replay-counterexample
python3 experiments/unit_line_obstruction.py
python3 experiments/tensor_product_trace_bound.py
```

Each writes its adjacent JSON report. The counterexample replay reads
the stored bases and checks their complete supports; it does not repeat
the numerical discovery or reconstruct every LLL basis. The original
probe does reconstruct the deterministic bases. Some other exploratory
scripts need NumPy/SciPy or PARI/GP; some historical PARI invocations
still use the original Homebrew executable path. Those are not required
for the commands above.

The following standard-library replays check block support, the quantum join, and the weighted graph search. The first checks exact minima and an
individual primitive coset. The second compares the finite join predicate
with exhaustive pairing and checks the two integer exponent certificates.
The third checks the directional search on unit and nonunit scalar multipliers, including threshold equality and two separate primitive flags. The quantum gate count is derived in the accompanying proof.

~~~sh
python3 experiments/block_support_search.py
python3 experiments/quantile_join.py
python3 experiments/weighted_graph_strip.py
~~~

The pairing-search replay compares complete bounded sets and minima with
independent rational enumeration. It constructs the dual probes of the
degree-four even-sum lattice from the input and recovers all 24 shortest
vectors. The optional index-17 check certifies squared minimum five by
exhausting the ball through four and exhibiting a vector at five.
Lean checks the signed squared-distance decrease and the depth bound.

~~~sh
python3 experiments/pairing_search.py
python3 experiments/pairing_search.py --index17-chain
python3 lean/check.py PairingSearch.lean
~~~

The native cofactor replay exhausts the degree-64 shortest shell and the
nonintegral dual cosets for the prime \(67073\). It certifies the
conjugate prime support and a rational lower bound on the mean absolute
embedding value. The Lean check covers the prime-exponent inequality
and the scalar bound for the rank-two metric.

~~~sh
python3 experiments/native_cofactor.py
python3 lean/check.py CrossPairRecovery.lean
~~~

With python-flint 0.9.0 installed, the artificial-split replay constructs two child lifts from the same prime and root and verifies both strict decreases. It also certifies the three empty lower shells using the modular autocorrelation test and checks the cut at the fractional center. The Lean check covers energy comparison, extraction from a certified family of splits, and the scalar consecutive-integer inequality.

~~~sh
python3 experiments/artificial_symmetry_cuts.py
python3 lean/check.py ArtificialSymmetryCut.lean
~~~

There are two separate Lean setups. The files in `lean/` were checked
with Lean 4.35.0 and mathlib commit
`56a005855ea17e0b0958f73ec801ae140b0a1679` (`v4.35.0`). The original
read-only setup lived next to the workspace in `../rumor`. To use a
different compatible installation, set:

```sh
export RUMOR_LEAN_BIN=/path/to/lean-4.35.0/bin/lean
export RUMOR_MATHLIB_PACKAGES=/path/to/project/.lake/packages
python3 lean/check.py
python3 lean/audit.py
```

The packages directory must contain mathlib and its dependencies with
their built `.lake/build/lib/lean` directories. No compiled Lean files
or external package cache is published here. A full first check includes
the generated characteristic-vector exclusion proof and can take
several minutes. The saved local audits cover 184 named statements,
with their documented mathematical scope; later tensor notes are not
new Lean proofs.

With the same pinned mathlib build, the focused support, orbit and directional energy
checks are

~~~sh
python3 lean/check.py BlockSupportSearch.lean OrbitProfileRigidity.lean WeightedGraphStrip.lean
~~~

The standalone proofs and released-paper audit in `research_sources/`
use the separate Lean 4.34.1 setup of the pinned upstream project:

```sh
gh repo clone anthropics/formal-math research_sources/formal-math
git -C research_sources/formal-math checkout 487d55985d80f85f6b749248c513ec43eae38336
cd research_sources/formal-math/lattices
lake build Solution.Paper1 Solution.Machine
cd ../../..
python3 research_sources/check_published.py
python3 research_sources/check_ball_isolation.py
```

This upstream build is substantial. Its source, license and toolchain
remain in that checkout, which is excluded from this repository.
`published_audit.json` records 248 named upstream statements;
`ball_isolation_audit.json` records 13 separate isolation statements.
These counts must not be combined into a claim about exact SVP. The
independent Comparator/nanoda replay was not performed.

Most research statements are mathematical arguments accompanied by
exact-arithmetic certificates. Consult each note and JSON report for
its dependencies, supplied verification witnesses and unproved steps.

## Focused canonical-code audit

After the established Lean 4.35.0 dependencies have been built with
`python3 lean/check.py`, run:

```sh
python3 lean/check_canonical_code.py
```

This compiles `CanonicalCode.lean`, checks all 16 named statements and
prints their axiom dependencies. Its JSON report explicitly excludes
the analytic frame, rational-subspace instantiation and optimizer. It
is separate from the earlier global audit; the earlier counts have
not been silently increased.

The exact subclass solver is independently replayable with Python's
standard library:

```sh
python3 experiments/block_energy_pruning.py
```

It checks eight YES/NO inputs, exact sphere endpoints, singular PSD
comparisons, an enormous within-block shear, and the unpromised-input
runtime guard. The replay's scope is the certified block class.


## Exact periodic response oracles

```sh
python3 experiments/periodic_response.py
python3 experiments/quartic_response.py
python3 lean/check_quartic_response.py
```

The Python commands use the standard library and write exact replay
reports. They evaluate supplied-boundary child responses, including
parity and Schur terms; they do not run the missing general exterior
optimizer. The focused Lean command uses the configured Lean 4.35.0 and
Mathlib setup. `QuarticResponse.lean` imports Mathlib directly, so this
focused check does not require the earlier workspace `.olean` files.
It proves the reduced quartic 625-window theorem globally, rather than
assuming an exact-CVP interface. Unit preprocessing and the general
quantum runtime are separate claims.


## Exact response-phase channel check

```sh
python3 experiments/response_phase_channel.py
```

This standard-library replay uses exact arithmetic in
\(\mathbb Q[X]/(X^4-X^2+1)\) for the 18-element Pell period quotient.
It checks character orthogonality, every tested phase's translation and
correlation identities, all eight shortest projections, and 648 joint
Bell/QFT probabilities with nonuniform amplitudes. The report preserves
both joint and marginal statistics. It audits the specified finite
channel; it is not a general quantum solver or a Lean circuit model.

## Certified weak scalar descent

```sh
python3 experiments/weak_scalar_collapse.py
python3 lean/check_weak_scalar_collapse.py
```

The Python replay certifies actual even/odd integral splits and their
PSD comparisons before descending to an exact fixed-rank integer leaf.
A failed comparison is an unsupported input, never an SVP NO answer.
The focused Lean check proves nonzero-child extraction, exact bounded
SVP equivalence and minimizer lifting for the displayed real block
form. Its report does not formalize the recursive matrix verifier,
LLL runtime or a universal normalization algorithm; it is separate
from the earlier audits.

## Exact ramified image-shell solver

```sh
python3 experiments/ramified_shell.py
python3 lean/check_ramified_shell.py
```

The Python replay uses exact integer/rational arithmetic and no external
solver. It checks global and prescribed primitive optimization on strong
families, dense module couplings, a noncanonical action, and explicit
resource/certificate refusals. The nonfree test checks its binary image
and sparse witness and records a resource limit, rather than claiming a
completed high-radius search. See the JSON report for precise coverage.

The focused Lean file proves actual affine scalar transport and global
decision equivalence, including the sharp integer floor radius used by
the implementation. Binary witness construction, geometric-sum identities,
runtime and a universal optimizer are outside that formalization.

## Robust integer-frame moment recovery

This replay additionally uses SymPy 1.14.0 for exact rational polynomial
arithmetic, Sturm root isolation and matrix nullspaces. With that dependency installed, run:

```sh
python3 experiments/integer_moment_recovery.py
python3 lean/check_integer_moment_recovery.py
```

The Python replay supplies its moment data explicitly, adds rational
noise, reconstructs exact moments, and recovers verified lattice vectors.
Cases include a 1302-bit Gram matrix, rectangular frames, large noncanonical
basis data, invalid/above-threshold/wrong-coset outputs, and a supplied small
finite-window Gibbs law. The diagnostic does not construct the missing
normalized moment source. Its default algorithm uses fresh randomness;
the recorded tests select a reproducible seed explicitly.

The focused Lean audit proves the bounded-denominator precision gate for
actual uniform integer features and degree-two/four tensor entries. The
thermal packing estimate, frame construction and moment factory are not
formalized in that file. Earlier global audit counts remain unchanged.


## Certified nonfree Fourier/Riesz transition

Install `python-flint==0.9.0`, then run:

```sh
python3 experiments/profile19_green_coupling.py
```

The replay verifies the cached dual basis by exact unimodularity,
Gram--Schmidt and LLL inequalities; it does not rerun LLL. Rational
zero classification and 512-bit Arb intervals certify Fourier couplings
from an energy-23 anchor to an energy-19 minimum in the existing nonfree
fixture. It computes a sufficient finite-grid exponent and joint block
probability bounds without enumerating the grid. The fixture's minimum
and primitive-kernel promises use the earlier certificates linked in
its JSON report. A supplied shortest witness validates this transition;
it is not a source for the proposed general quantum trial. No uniform
descent or runtime bound follows from this single case.
