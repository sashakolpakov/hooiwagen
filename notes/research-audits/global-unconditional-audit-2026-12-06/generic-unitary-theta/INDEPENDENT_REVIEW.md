# Independent arithmetic and implementation review

The generic basis-only transfer passes this independent review. The control
imports no generic solver code and does not rerun the solver. Its protocol and
all inputs were [frozen](../../../../code/research-audits/global-unconditional-audit-2026-12-06/generic-unitary-theta/independent_freeze.json) before checking the archived
[five-case run](../../../../code/research-audits/global-unconditional-audit-2026-12-06/generic-unitary-theta/run_20261206T223906_637674Z.json).

The pre-existing exact rational Gram-ball enumerator reduced each tiny input
by a verified unimodular LLL transformation and enumerated its entire ordinary
ball through energy 2. It returned 33, 33 and 129 vectors, respectively, using
65, 65 and 417 recursion nodes. Every vector's integral original-basis
coordinates and exact energy were checked; duplicates were excluded. The
three theta prefixes independently match [1,8,24], [1,8,24] and [1,16,112].

All 15 saved witnesses at nonempty grades across all five cases also pass
independent rational matrix substitution into the original basis and exact
physical-energy checks. This includes the 304-bit sheared input. No degree-32
ball was enumerated. The complete independent check took 0.042 seconds;
[independent_results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/generic-unitary-theta/independent_results.json) records the controls and
all 195 tiny ordinary-ball vectors.

The structural checks are consistent with the implementation:

* Integral determinant-one Gram and integral signed rotation certify a
  self-dual R-stable coefficient lattice. Its trace dual is bar(I)^(-1), so
  this is a canonical unitary ideal.
* Dualizing I+R gives I intersect R because both I and R are self-dual. The
  column-HNF quotient conventions match the lower-triangular reductions.
* If y centers to a/D=y−s, then membership of a/D+u requires [u]=[s], which
  matches the program's target syndrome; the sign is correct.
* Centering at odd denominator gives nonnegative coordinate costs. The
  bounded u range includes every coefficient that can have physical energy
  at most the cap, so intermediate truncation is safe.
* Full syndromes are retained even when a coset's order D is smaller than N.
  The cost/character relation restricts a layer's reachable support rather
  than assuming that the finite group splits. The mixed-prime, two-pair and
  residue-degree-two controls exercise this distinction.
* Zero has a scalar orbit of size one; every nonzero orbit has size 2n.
  Counts receive exactly those multiplicities.

One scope detail matters for the next compression proposal. Every coset in
all five fixtures passes the centered-baseline filter. In the two degree-four
fixtures, only 32 cosets contain positive-energy vectors through 2, out of
697 and 289; including the origin gives 33 occupied cosets. The degree-eight
case has 48 positive-energy occupied cosets and the origin, while each
degree-32 case occupies all 193 cosets through 4. These numbers are derived
from the saved orbit records, not a new quotient scan.

The solver pays for unsuccessful transfers, quotient boxes, and generator
permutations. It therefore establishes the stated numerical-index algorithm,
without converting exact occupied-coset acquisition into an unpriced oracle.
