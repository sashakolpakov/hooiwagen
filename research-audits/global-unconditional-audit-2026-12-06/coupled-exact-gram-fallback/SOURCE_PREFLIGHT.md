# Source-only PARI convention checks

No GP command, arithmetic probe, producer or checker was executed for these
checks. The sources were read against the official PARI manual on2026-12-07.

The documented [`system`](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Programming_in_GP__other_specific_functions.html#system)
return is the shell return value. On this Unix platform zero means success;
therefore `system(checkpoint_move)!=0` correctly rejects a failed move.
The same convention is already used in the frozen marked-prefix producer.

The documented integer [`%`](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Standard_monadic_or_dyadic_operators.html)
operator returns the nonnegative modular representative, including for
negative input tokens. Its positive-modulus result agrees with the specified
Python replay recurrence. The digest is only an ordered-stream comparison;
the independent reconstructed tree supplies coverage.

The [`qfgaussred`](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Vectors__matrices__linear_algebra_and_sets.html#qfgaussred)
documentation assigns square coefficients to the diagonal and the linear
form coefficients to each row's off-diagonal entries. The new preparation
does not rely on a convention guess: it constructs the actual unit-upper
matrix consumed by the search and verifies exactly
`H=R^T diag(d) R` with all `d_i>0`. A mismatch rejects preparation. No
floating approximation or unverified triangular conversion is accepted.

If an external stop leaves an energy-34 checkpoint, the inherited lower
bound and validated word would suffice for exactness. The producer's
external-stop record conservatively remains UNKNOWN; this is an explicitly
retained reporting limitation, not a stronger search requirement.
