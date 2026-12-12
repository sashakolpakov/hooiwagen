# Posthoc nonprimitive-row assessment, fixed before running

The original primitive-row experiment remains frozen. Reuse exactly its public
identity-n4-q16 and dense-n8-q16 fixtures and its LLL basis-row discovery schedule.
Retain all discovered nonzero rows after simultaneous signed-rotation deduplication.
For each row (a,b), form the exact full-rank image-ideal basis
J = HNF([M_(a+bH), Q M_b]). Verify full rank and image inclusion. Deduplicate these
image bases. Make at most one exact-arithmetic LLL basis reduction per distinct
image and use its shortest basis-vector energy as an upper bound u on lambda1(J)^2.
Primitivity is not required. No exact image-SVP calls occur in this assessment.

Group all rows by field proportionality and compute the exact optimistic
trace-only ceiling with beta_g = min_(i in g) ||(a_i,b_i)||^2/u_i. Since the true
image minimum d_i is at most u_i, this ceiling is at least the true portfolio's
trace ceiling. If this upper ceiling is at most incumbent-1, no positive
semidefinite reweighting of these rows can certify that incumbent; stop the
extension without image-SVP work. Otherwise record the ambiguity and freeze a
separate image-pricing protocol before exact image optimization. Each whole
assessment case has a 90 second process cap. Preserve errors and timeouts.

No stored graph minimum, short vector or graph-ball enumeration is used in row
discovery or image assessment. The original LLL-computed incumbents are retained
only for the final comparison. This is a finite portfolio assessment, not a
statement about all integral rows or an unconditional complexity theorem.
