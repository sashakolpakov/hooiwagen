# Frozen finite controls

This panel checks product normalization and arithmetic, not global certificate
coverage. It is frozen before its first execution. The solver source hash
and this protocol hash are recorded in `freeze.json` before the run.

The product cases (n,r,shear,lambda) are (2,2,true,3/2) and
(4,1,false,2), each with two written factors. The source fixes the shifts,
nonorthogonal integral shear, and invariant metrics. Each reference builds
the polynomial from a direct Pfaffian and contracts its ambient coefficients
against the rational inverse Gram. The formula separately uses the local
complexified covariance. Root owns the separate single-polynomial panel;
this script does not duplicate that run.

The level panel compares every h modulo m, m=1,...,32, and cap=0,...,24
with literal nonnegative level-pair counts. It then verifies the Gaussian
(h,m)=(5,16),(17,32) examples and three 256-bit modulus examples with
analytically specified minima. The large cases do not enumerate residues
or energy levels. They are arithmetic relaxation tests, not lattice lifts.

One subprocess gets 60 seconds total. On a failure or timeout, retain the
partial results and error; do not silently modify and relabel the frozen
run. Case-boundary JSON writes preserve completed cases. Any correction
must receive a separate source/freeze record and state its reason.
