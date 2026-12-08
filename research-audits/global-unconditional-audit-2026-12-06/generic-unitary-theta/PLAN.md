# Frozen generic-unitary theta replay

The algorithm accepts only a rational coefficient-basis matrix (vectors are
columns) and an integer energy cap. Prime/root metadata and expected results
are excluded from its interface. Validation requires an integral Gram matrix
of determinant one and integral action of the coefficient signed rotation.

Before running the solver, the following cases are fixed, with a **30-second
limit per case**, including setup, transfer, and witness verification:

1. Archived degree-32 canonical ideal basis, cap 4, intersection index 193.
2. The same basis with the five fixed large elementary column shears in
   `freeze_main.py`, cap 4.
3. Degree 4, the product of the twists at 17/root 2 and 41/root 3, cap 2,
   expected intersection index 697.
4. Degree 4, two different conjugate pairs at 17, cap 2, expected index 289.
5. Degree 8, a residue-degree-two pair at 7, cap 2, expected index 49.

The first two bases are frozen from the archive; tiny bases are produced by
explicit GP ideal arithmetic before transfer. Fixture generation uses no SVP
solver. The solver sees no expected index or theta coefficient. The degree-32
prefix is compared with the prior independently verified result only after
the new computation. Tiny cases receive independent ordinary bounded-energy
enumeration and direct basis-membership witness checks.

Failures and timeouts are retained in a uniquely named run artifact, together
with the last progress state and accumulated work. A failed run is not silently
replaced by a successful rerun. Counts of attempted/rejected transitions are
reported. The complexity remains polynomial in numerical intersection index;
this is not a quasipolynomial bound in written input length.
