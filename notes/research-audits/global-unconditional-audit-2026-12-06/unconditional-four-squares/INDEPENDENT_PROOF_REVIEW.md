# Independent arithmetic and complexity review

Initial algebra review performed before execution on 2026-12-06. This checks
the mathematical algorithm in `four_squares.py`; final execution and review
status is recorded below. The upstream GP replay is preserved. The construction follows
the amended trial in [Pollack--Trevino, Section 4](https://www.pollack-math.net/finding4squares.pdf),
whose unconditional algorithm differs from that paper's ERH-dependent
first algorithm.

## Exact arithmetic

The Gaussian gcd rounds the two coordinates of `a conjugate(b)/Norm(b)`
to nearest integers. Its remainder has norm at most `Norm(b)/2`.
For a verified square root s of -1 modulo an odd residual p, the Gaussian
gcd of p and s+i has norm p even when p is composite. This follows from
Lemma 1 of the source, with coprime coordinates s and 1. No primality
test is implicit in the acceptance condition.

Hurwitz quaternions are stored as twice their coordinates, all even or all
odd. Multiplying stored vectors therefore requires the raw Hamilton
product divided by 2, and norm is the sum of stored squares divided by 4.
The code uses both conversions correctly. In the gcd, the raw stored
product divided by `4 Norm(b)` gives `a conjugate(b)/Norm(b)`.
The update is `a-q b`, hence it computes a common **right** divisor, as
required by the source's Lemma 2.

The two nearest candidates are the coordinatewise nearest integer point
and the coordinatewise nearest point of `(1/2,1/2,1/2,1/2)+Z^4`.
For integer-grid distances r_j in `[0,1/2]`, the two squared distances
are `sum r_j^2` and `sum (1/2-r_j)^2`; their sum is at most 1. Thus their
minimum is at most 1/2 and each nonzero gcd remainder halves the norm.
The code compares these distances after a common exact scaling, including
negative coordinates and ties.

The 16 all-half norm-one units exhaust the needed integralization choices
for a half-integral Hurwitz gcd; an integral gcd is retained immediately.
Left multiplication by such a unit preserves both norm and the right-gcd
property. The resulting four integral squares represent the reduced odd
input, and multiplication by the saved Gaussian prefactor restores the
original input's norm.

The primitivity condition in Lemma 2 is substantive. Here it holds because
each small rational prime uses one fixed Gaussian factor orientation,
all its powers are removed from the residual, and the remaining Gaussian
gcd cannot have both conjugate prime factors: otherwise the rational prime
would divide s+i. Consequently the constructed z,w are coprime. The code
also checks this assertion and all final norm identities.

## The integer bit-length cutoff remains unconditional

Let l be the original input bit length. Sieve and trial division up to l
have polynomial cost. The residual odd integer n has bit length at most l.
The code then uses cutoff `L=bitlength(n)` and multiplies n by the missing
3-mod-4 primes at most L. Elementary prime-product bounds imply
`log N=O(log n)=O(l)` for the resulting odd modulus N. Earlier stripping
removed a superset of the required small 1-mod-4 factors of n.

One can prove polynomial expected cost without retaining the paper's
optimized smooth-number count. For sufficiently large odd N, consider the
primes p in `(N/3,2N/3)` congruent to 1 modulo 4. The fixed-modulus prime
number theorem gives `Omega(N/log N)` such primes. None divides N, since
otherwise the integer N/p in `(3/2,3)`
would be 2, contradicting oddness. Each is an acceptable residue r.
If p is at most L the stripping leaves residual 1 and succeeds immediately;
if it exceeds L the modular-square-root test succeeds with probability
1/2. Thus changing the cutoff does not exclude these successful trials.

The exact solution-count formula of the source's Lemma 3 gives at least

    N product_(q|N) (1-1/q) = phi(N)

pairs x,y modulo N for every such residue. A uniform trial therefore
succeeds with probability at least a constant times
`phi(N)/(N log N)`, which is `Omega(1/(log N log log N))`.
The reduced integers at most 20 are handled by the fixed literal table.
For the finitely many smaller moduli not covered by the asymptotic prime
count, residue r=1 has positive probability by Lemma 3 and always succeeds;
their maximum expected trial count is an absolute constant. Consequently
the expected number of trials is polynomial in l. No additional fallback
or enlargement of the literal table is required.

Each trial uses polynomially many operations on O(l)-bit integers:
bounded trial divisions, modular exponentiation with verification, and
Gaussian/Hurwitz gcds with geometric norm descent. Gaussian products
have norm bounded by r or the original input; quaternion operands and
temporaries have polynomial bit length. Thus this version has
unconditional expected polynomial **bit** cost. This argument does not
assert the sharper operation bound from the paper for the adapted code.

The expectation is over a fresh uniform random source. A frozen seed is
useful for reproducibility but is not by itself an expected-time theorem.
The implementation's observed bit counter also does not measure hidden
temporaries inside Python's native modular exponentiation.

## Scope of the adapter

Replacing the exhaustive integer leaves removes an implementation
bottleneck in the existing real-dyadic four-square replay. Exact field
identities and its normalization descent remain necessary checks. Neither
this backend nor those replay checks implement Lenstra--Silverberg,
quantum ideal arithmetic, or the full arbitrary-input shell-doubling
pipeline, and they do not supply a global SVP optimizer.

## Final execution and focused artifact review

The first frozen panel completed in 25.2308 seconds under its single
30-second process-group cap. The saved verifier records 223 panel integer
identities, nine integer leaves, and both additional exact field identities.
I reviewed the process-group deadline, GP success/error checks, adapter
boundary and final README; their stated scope and nested timing accounting
are accurate. I did not repeat the solver or the root's independent norm
certificate replay. Python's decimal conversion limit was disabled in the
adapter interfaces before freezing, so it does not silently restrict them
to 4,300-digit inputs.

The frozen norm verifier checks identities in the full cyclotomic field.
To check the additionally required *real* subfield membership, I separately
verified all eight returned field coordinates are fixed by conjugation;
the four rational-target coordinates are also rational. This check imports
neither construction nor verifier routines and preserves frozen artifacts:
[checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/independent_real_check.py),
[exact result](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/independent_real_results.json). It found no defect in the
returned representations. The integrated GP implementation remains limited
to real degrees 1, 2 and 4, as the README explicitly states.
