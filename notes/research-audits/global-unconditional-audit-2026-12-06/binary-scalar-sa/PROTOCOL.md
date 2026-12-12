# Exact positional-integrality certificate controls

Freeze these cases before execution. For magnitude widths 1, 2, 4, 8, 16, 32
and 64, use targets `-1/3`, `1/3`, `(2^bits-1)/2`,
`floor((2^bits-1)/3)+1/3`, `2^bits-1+1/3`, `0`, and `2^bits-1`.
Test both unsigned and signed magnitude encodings. Feasible integer targets
must return a checked assignment; every other outcome must provide an exact
flat rational SA identity for -1 with nonnegative literal-cylinder weights.
The verifier expands those rows independently of the digit-forcing procedure.
Record all exceptions. No numerical LP is used.

For widths at most four, independently enumerate all bit assignments to
compare satisfiability. Store full sparse certificates through width eight;
for larger controls record sizes, hashes and exact-verification results.
The deterministic constructor permits regeneration without overwriting the
ledger. These controls validate the constant-degree scalar lemma used inside
the general energy-parameterized argument; they do not test unrestricted
quasipolynomial SVP.
