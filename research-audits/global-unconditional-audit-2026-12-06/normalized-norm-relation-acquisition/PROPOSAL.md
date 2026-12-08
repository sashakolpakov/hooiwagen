# Basis normalization before norm-relation acquisition

Design only: no arithmetic or benchmark has run. This is a separate version
of the [first acquisition experiment](../dual-gram-relation-acquisition/README.md),
whose frozen inputs, failures, corrected verification and full-bank lower
bounds remain authoritative and unchanged.

## Fixed comparison and limits

Reuse the exact four `G,J,B` cases in the old panel, in the same order: native
anisotropy at cap 1, its dense integral chart at cap 1, dense degree-four
modulus-four graph at cap 5, isotropic input at cap 4. The old outcomes are
read-only comparison data; do not repeat the old optimizer scripts or their
unnormalized attempts. No short vectors, slopes, relation rows or known
transport inverses enter the new solver.

Each new case gets **30 seconds** for ordinary basis reduction and both
acquisition banks, including startup and serialization. Independent checking
gets **60 seconds**, inside a **200-second aggregate process-group cap**.
All attempts, incomplete reductions, missing covers and timeouts are retained.
No outcome-dependent change of cap, bank, basis rule or fixture is permitted.
Fixture copying and source hashing are timed separately. Review all producer
and checker sources before sealing and the single run.

## One input-only normalization

Apply the existing exact rational Gram-LLL routine to the original `G`, with
`delta=3/4`, nearest-integer ties up, descending size reductions and at most
20,000 processed iterations. If its row transform is `T`, put `U=T^T` and

`G'=U^T G U`, `J'=U^-1 J U`.

Verify integral unimodularity, both transport identities and the exact LLL
inequalities when reduction completes. A valid incomplete basis remains
usable but is not called LLL-reduced. Count all normalization work and written
heights separately from the subsequent polynomial-lattice reductions.

From `G',J'` acquire the first two independent standard-vector scalar orbits,
exactly as before. The resulting rational chart is an algorithmic choice, not
an intrinsic or canonical bank. No cap-based invariant-core cut, repeated
chart search or zero-lock closure is included; the experiment isolates basis
normalization and the smaller relative-norm representation.

## Absolute bank

Call pinned, read-only core functions from the first experiment on the
**new normalized input**. Do not invoke its frozen runners, constructors or
saved checking main. Reuse its 25 primitive coefficient-integral quartics,
full image HNF/lifts, exact Gram-LLL, three reference scalings, verified radial
SOS reduction and bounded common-parameter selection. Keep the previous
algorithm's unsupported outcomes explicit. Transport every returned line
back by `U` and independently verify it against original `G,J` and the full
integer lattice.

The previous no-combination bounds remain statements about the old banks.
They do not forbid a new bank after a different input-derived orbit chart.
Conversely ordinary LLL alone gives no general successful-bank guarantee.
For each new bank also record the inherited exact lower bound from the
smallest Gram--Schmidt squared length of its verified integral basis. If this
length times the relevant cap power is at least one, it certifies that no
integer combination in that fixed bank can pass the strict norm test. This
uses already computed data and is distinct from merely finding no LLL row.

## Half-degree Gaussian coefficient bank

In the same normalized orbit chart write

`A(Z)=Norm_(E/Q(i))(z1-Z*z2)=A0+A1*Z+A2*Z^2`, `E=Q(zeta_8)`.

For `z1=a+b*zeta_8`, `z2=c+d*zeta_8`, with Gaussian linear forms `a,b,c,d`,

`A0=a^2-i*b^2`, `A1=-2*a*c+2*i*b*d`, `A2=c^2-i*d^2`.

Expand these three Gaussian quadratics in the actual integer coordinates.
For each, clear the denominators of all real and imaginary coefficients and
divide by the gcd of the resulting integer coefficient list. This fixes a
positive rational multiplier `lambda_j` with proved Gaussian-integer physical
coefficients. No unproved value divisor or further saturation is used.

The three raw polynomials are independent over `Q(i)`; equivalently their
Gaussian coefficient space has real dimension six. Use the full `Z[i]`-span
of the normalized columns, not a subset of evaluations. The coefficient-bank
integrality is proved by its displayed physical coefficients, so exact
Vandermonde inversion to acquire its Gram loses no integrality guarantee.

Acquire three evaluation kernels at `Z=0,1,2` by

`Gamma_ab=Norm_(E/Q(i))(ell_a H^(-T) conjugate(ell_b)^T)`.

Invert the exact three-point Vandermonde matrix and apply the recorded column
scalings. This is the holomorphic product-reference Gram from
[relative-norm acquisition](../RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md).
For `Gamma=A+i*B`, realify it as `[[A,B],[-B,A]]`. One exact rank-six Gram-LLL
then supplies Gaussian-integer combinations `P`. Accept only
`kappa(P)*cap^2<1`, which forces `P=0` because a nonzero Gaussian integer has
squared modulus at least one. Adjoin `i*P` to each certified relation without
another search; retain the exact Gaussian span and all integer lifts.

There is no numerical-energy loop and no comparison of real and imaginary
parts using separate, weaker thresholds. All field operations, six-dimensional
reduction, scaling heights and failed tests are counted.

## Exact low-degree readout

Let `W` be the Gaussian annihilator of the acquired relation space, rescaled
back to raw coefficient polynomials of degree at most two. If it is zero,
all three coefficients vanish and the only word is zero. Otherwise take the
monic polynomial gcd of a rational Gaussian basis of `W`.

If that gcd has positive degree, every nonzero finite-ratio candidate's norm
polynomial is divisible by it. Its roots must therefore be among the at most
two roots of the gcd. Acquire exactly the roots lying in `E`; for each root
`alpha`, verify that `Norm_(E/Q(i))(alpha-Z)` lies in `W`. Retain only the
corresponding saturated field lines. If none survive, this is a valid
nonzero exclusion. A nonconstant gcd also excludes the infinity word, whose
norm polynomial would be a nonzero constant.

If `W` consists only of constant polynomials, return the infinity line. In
every other constant-gcd case, report an unresolved readout. Do not infer an
empty candidate set from that decline.

Degree-two field membership is exact: for a quadratic discriminant `Delta`
in `Q(i)`, its square root lies in `E=Q(i)(zeta_8)` precisely when `Delta` or
`Delta/i` is a square in `Q(i)`. Gaussian rational square tests reduce to
exact rational square tests. Save the root, polynomial and norm-pattern
identities. This tests a genuine Gaussian gcd construction and includes
codimension-one readout without assuming every useful space has that rank.

## Independent verification and accounting

Pin all reused sources, inputs and old-result hashes. The new checker will
verify ordinary normalization and original-coordinate readout separately,
and reuse pinned independent core utilities for the absolute bank. It will
recompute the Gaussian coefficient quadratics, their complete real dimension,
holomorphic kernel by an ambient contraction, realification, exact LLL and
all accepted inequalities. It will verify Gaussian spans, gcd divisions,
field roots, norm-pattern membership, line saturation and transport.

The same complete physical controls are available independently of optimizer
outcomes: nine through-cap words in each anisotropic chart, the graph's
through-five exclusion plus its six-energy witness, and the isotropic ball.
The old records supply comparison only. Save separate normalization,
absolute-bank and relative-bank counts, selector outcomes, written heights
and timings, plus total process/startup cost. This proposal makes no prediction
of transported or dense-graph success and no unrestricted SVP claim.
