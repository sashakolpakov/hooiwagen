# Independent review of the frozen Gaussian certificate run

The frozen run and independent checker pass. This review read the saved
artifacts and recomputed their hashes; it did not rerun the constructor,
checker, or physical reference enumeration. All eight source/input hashes
in [freeze.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-energy-certificates/freeze.json) match. The separate checker, panel, and raw
result hashes recorded in [independent_results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/gaussian-energy-certificates/independent_results.json)
also match their current files.

The independent checker imports no constructor. It binds each returned
input exactly to the corresponding frozen panel record, derives the
polynomial identities independently, checks complete energy/correlation
covers, checks Gaussian Euclidean and Bezout transcripts, and verifies
the witnesses in the original graph and Gram. It independently reconstructs
all three reported energy-context, correlation-pair, and division counts.
The changed-coverage, changed-polynomial, and changed-Bezout controls are
all rejected.

For `h=1+4i`, `Q=16`, cap 17, the saved complete exclusion checks 170 energy
contexts, three correlation leaves, three Bezout certificates, and seven
Gaussian divisions. The cap-18 query returns a verified energy-18 graph
word. The separate physical reference examined all 6,561 points in the
fixed box and found exactly eight nonzero words through cap 18, all of
energy 18. The Smith check uses all 36 two-by-two minors and obtains their
gcd 4, hence scalar orbit floor 2. The two-energy relaxation still permits
`S=T=2`, so the additional correlation and divisibility information has a
real effect on this input.

The certificate's Gaussian extraction is sound even when the returned
generator norm is strictly below the proposed `S`. With
`g=SQ/gcd(r-Sh,SQ)`, the transcript proves that every word at that level has
first coordinate divisible by `g`; conversely `(g,rg/S)` is an integral
graph word of energy `Norm(g)(S+T)/S`. Requiring equality of those norms,
or separately solving a norm equation, would be unnecessary. The zero
first-coordinate branch is treated separately. The pure-axis control is
a feasibility witness, not a shortest-vector assertion.

The saved process exited successfully within its 30-second process-group
cap, in 0.144614 seconds including startup and independent checks. These
are one-run classical measurements. The complete constructor is polynomial
in the numerical energy threshold and uses the Gaussian PID. It acquires
the lower certificate on the main input; the matching upper witness was
already a public basis column. It neither proves a uniform bound in the
binary threshold nor supplies the unrestricted growing-conductor result.
The main `S=T` branches also admit quadratic norm interval arguments, so
the experiment is not a separation from every arithmetic quadratic method.

Reviewed by `/root/proof_audit` after the single frozen run, 2026-12-06
America/Toronto.
