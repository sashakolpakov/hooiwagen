# Independent review of the frozen binary Gaussian optimizer

The one frozen run passes. This post-run review read the saved results
and recomputed hashes; it did not rerun the optimizer or checker. All
nine source/input hashes match the freeze. The independent checker's
separate panel, result-artifact, and checker-source hashes also match.

The checker imports no solver. It receives the full frozen records but
verifies that the optimizer received only the public metric/action keys,
never the provenance transport or expected outcome. It replays module
recovery using FLINT rational matrices, Gaussian Bezout identities and
the original action, checks the eliminated columns and unimodular basis,
and verifies every metric transport and reduction operation. It checks
all closed norm-four second coordinates and every nearest tie, the
Schur lower bound, the exact minimum, the original-coordinate witness,
and independently reconstructed structural work counts.

The saved outcomes are 12 complete minima, two correct rejections, and
one deliberate zero-work interruption retaining a valid incumbent with
no completion certificate. The five fixed independent boxes contain
1,341 points in total. Their minima are respectively 1, 2, 11/5, 18,
and 13. The transform, omitted norm-four endpoint, omitted nearest tie,
and changed-witness corruptions are all rejected.

The 1024-bit unscreened graph required 322 reduction iterations, 321
swaps, and 16 completion candidates. Its recorded maximum observed
numerator size was 2048 bits. Marked inputs acquired Gaussian bases
from their ordinary written coordinates, and the large rational metric
retained its nonintegral minimum after the separate dense transport.
These are fixed-panel observations, not a claim that 16 candidates or
this iteration count is universal. The proof allows up to 52 candidates
and polynomially many swaps in the written input height.

The aggregate process time was 1.185296 seconds, including startup and
independent verification. Saved solver times total 0.110684 seconds;
the independent checker process took 0.938215 seconds, including its
startup, with 0.822400 seconds measured inside the checker. The complete
worker took 1.110691 seconds. No numerical-energy scan, large-coordinate
reference enumeration, or external shortest-vector oracle was used.

The scope is arbitrary rational binary Gaussian Hermitian metrics,
including input-only marked four-dimensional recovery. The separate
tensor theorem extends its use as a factor while retaining the base
lattice minimum. This result does not solve exact SVP in unrestricted
growing conductor or rank. The proof and its boundary are recorded in
[the mathematical audit](../GAUSSIAN_TENSOR_AND_CORRELATION_AUDIT.md).

Reviewed by `/root/proof_audit`; frozen sources and outputs are unchanged.
