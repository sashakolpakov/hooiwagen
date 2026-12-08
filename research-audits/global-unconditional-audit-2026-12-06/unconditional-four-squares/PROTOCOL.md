# Frozen unconditional integer four-square backend and GP adapter

Implement Pollack–Treviño Section 4's amended randomized trial, using Gaussian
and Hurwitz Euclidean gcds. No large factorization, primality test, ERH search,
or exhaustive four-square fallback is permitted. A literal table for 0..20
supplies the constant-size base case. Sieve primes only up to integer bit
length, a constant-factor replacement for log(n). Claim unconditional expected
polynomial bit cost, not the paper's optimized operation bound verbatim.

The library accepts an injected random source and defaults to SystemRandom.
The reproducible panel uses Random(202612070413); GP leaf workers use that
integer plus their successive leaf IDs. The fixed seed is test configuration,
not a statement about the algorithm's uniform-random expected running time.

Preserve experiments/dyadic_four_squares.gp. Build an isolated adapter replacing
only four_integer(m) with a call to the new Python backend. Retain its field
tower and exact normalization checks, including the existing large-denominator
stress construction. This is not the whole saturated-embedding or
conductor-doubling pipeline.

Freeze sources, adapter and panel before execution. One process group has a
**30-second total cap** for all 223 integer inputs, the existing quartic replay
and two additional tower checks. Include GP and leaf-worker startup in that
cap. Do not tune the seed, weaken the target or replace failed records.

Integer panel: n=0..200; for b=64,128,256,512,1024 test 2^(b-1),
(1+floor(sqrt(2^(b-1))))^2,
(2^(b/2)-1)*(2^(b/2-1)+1), and 2^(b-1)+2^(b-3)+12345;
also test 3^40 and 3^646. Freeze every integer before the run.

Additional tower targets: the rational (2^128+51)/(2^64+13) at d=1, and the
genuinely nonrational full-quartic 2^160+zeta_16+zeta_16^(-1) at d=4. The latter
has no supplied representation. Verify exact field norm identities and all
normalization checks. Record every rational leaf's integer input and output
for independent verification. Preserve failures and timeouts.

Record per-call trials and rejection reasons, small-factor work,
Gaussian/Hurwitz gcd steps, integer/half-integer quotient choices, unit
normalization attempts, and observed maximum integer bit lengths. The bit
counter excludes hidden temporaries inside native modular exponentiation;
state this limitation. Record setup, GP process and verification separately.

A separate verifier imports no backend routines. It checks four integral
outputs and exact sum of squares for every integer call and every tower leaf.
A timeout is incomplete even if preceding individual identities passed.
