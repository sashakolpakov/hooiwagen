# Independent public-line checks

The root will check the public-line solver against direct finite-residue graph
optimization on all degree-two multipliers at moduli 2, 4 and 8, all degree-four
multipliers at modulus 2, and eight degree-four/modulus-four multipliers from
Python `Random(20261209)`. The solver receives only degree, modulus and the
public multiplier. A decline is retained, not counted as a solved instance.
Every certified witness must attain the independent minimum. A claim of a
complete shell must match the independently enumerated shell, including all
midpoint lifts and pure-modulus axes.

Separately check saturation of twelve degree-two candidate slopes with
denominators 1, 2, 3 and 6, and four degree-four candidate slopes with
denominator 2, using the same seeded generator and moduli 2 or 4. For each
candidate compute `U=(H-rho)/Q` independently by coefficient arithmetic.
Exhaust all first-coordinate residues modulo its common denominator (skip no
case). Membership in the returned basis must agree with integrality of the
explicit negacyclic product `U*x`. Its basis determinant must equal the index
obtained by counting these residues.

Use the API's ordinary exact checks and a 10,000-node, 10-second inner search
cap for the small public instances. Retain budget stops and all failed checks.
No planted line, source ideal, short vector, or exact minimum is passed to the
solver. This is a soundness check on fixed small cases, not a runtime theorem
or an estimate of its success on unrestricted inputs.
