# Distinct-factor valuation catalogs: frozen finite control

This is a new exact arithmetic control of
[the weighted-content theorem](../WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION.md).
It reruns no lattice optimizer and makes no SVP coverage claim.

The five inputs are fixed before execution:

| name | prime | affine forms |
|---|---:|---|
| binary-three | 2 | x, y, x+y |
| binary-four | 2 | x, y, x+y, x-y |
| binary-near-1000 | 2 | x, y, x+y, x+(1+2^1000)y |
| binary-affine-cover | 2 | x, x+1 |
| ternary-projective-cover | 3 | x, y, x+y, x-y |

For each case t is its number of forms. The constructor recursively enumerates
residue digits, discards branches where all currently active forms vanish, and
records one actual residue witness for each retained valuation vector. Its
maximum depth must be at most t and every recorded valuation must be less than t.
It evaluates the catalog at every positive weight vector in {1,2,3}^t, together
with the fixed large vectors: all weights 2^200; one weight 2^200+i and the rest
one for each index i; and weights 2^200+i for every index i. No search precision
depends on these weights.

An independent checker imports no constructor code. It enumerates ALL residues
modulo p^t in R coordinates, independently caps each valuation at t, and compares
the resulting minimum against the catalog for every weight vector. It separately
requires an uncapped actual witness attaining that value. It also checks every
catalog entry against literal residue valuations and rejects three corrupted
artifacts. The finite oracle proves the infinite-domain minimum only together
with the independently reviewed bounded-depth theorem; this control does not
replace that theorem.

The wrapper first hashes these sources and writes an exclusive freeze manifest.
One fresh process group receives a 30-second total deadline, including constructor,
checker, serialization and startup. All output paths are exclusive. Failure,
timeout and partial records remain; no automatic retry or tuning is allowed.
Output includes exact catalog sizes, recursion counts, residue counts,
coefficient heights, weight heights, minimum comparisons and timings.

The near-coincident input tests that a 1000-bit separation does not require 1000
valuation levels. Large weights test compact valuation acquisition, not printing
an ideal generator with exponentially many bits.
