# Frozen Gaussian energy/correlation certificate compiler

Freeze all implementation, input and independent-checker hashes before one
execution. The complete process group, including startup and independent
verification, has a 30-second hard cap. Preserve every rejection, invalid
input, interruption and failure. Do not rerun or replace archived results.

Input a Gaussian row h=a+bi, positive even modulus Q, and integer energy cap
B. The lattice is y=h*x+Q*k, x,k in Z[i], with physical energy |x|²+|y|².
Construct and validate its integral four-dimensional Gram and Gaussian
marking. Acquire the integer polynomials S=|x|², T=|y|²,
R=Re(y*conj(x)), I=Im(y*conj(x)) in the four original integer coordinates.
Derive exact polynomial identities for their congruences and for
ST=R²+I² and S*y=(R+iI)*x. No variable's integrality is assumed without its
explicit integer polynomial.

Enumerate every nonzero nonnegative energy pair S,T with S+T<=B, in
lexicographic S,T order. Charge each attempted pair. Prune by
T=|h|²*S modulo 2Q, then enumerate only residue-compatible R,I in
[-floor(sqrt(ST)),floor(sqrt(ST))]. Charge all candidate pairs and reject
R²+I²!=ST. For each surviving level compute an exact Gaussian gcd and
Bezout certificate for c=gcd(R+iI-S*h,S*Q). Set g=(S*Q)/c.

Every true vector in this level has x divisible by g. If |g|²>S, reject.
Otherwise acquire x=g, y=(R+iI)*g/S and verify its original graph membership
and energy |g|²*(S+T)/S<=B. This can return a cheaper word than the proposed
covariance and needs no norm-representation oracle. At S=0, use the pure
axis bound Q² and return (0,Q) whenever it fits. Stop at the first verified
witness. Exhausting all contexts certifies emptiness; an interrupted
construction makes no emptiness claim. Default instrumented work cap is
200000 per case. All Gaussian division steps and coefficient heights are
recorded. There is no primal coefficient-vector search in the constructor.

The fixed panel is:

| Name | h | Q | B | Preregistered result |
|---|---|---:|---:|---|
| main-cap17 | 1+4i | 16 | 17 | Complete exclusion |
| main-boundary18 | 1+4i | 16 | 18 | Acquired witness |
| energy-control5 | 1+2i | 8 | 5 | Complete exclusion |
| energy-boundary6 | 1+2i | 8 | 6 | Acquired witness |
| pure-axis | 0 | 2 | 4 | Acquired witness |
| odd-modulus-invalid | 1+4i | 3 | 1 | Invalid input |

The main public basis column x=1,y=1+4i already has energy18; it supplies
an input-derived incumbent, not a supplied hidden shortest vector. Its
Smith degree-two determinant-divisor floor is2, and its energy content is2.
The weaker two-energy relaxation accepts S=T=2 at energy4. The main proof
must retain this comparison and show where correlations and global Gaussian
divisibility add information. For this fixture S=T, so simpler squared-norm
inequalities also give the correlation intervals; the quartic identity is
not claimed uniquely necessary among all quadratic-plus-arithmetic methods.

An independent checker imports no constructor. It expands all defining and
derived polynomial identities, checks complete energy/correlation coverage,
each Gaussian divisibility/Bezout certificate, and every returned witness in
the original Gram. It checks the marking, energy content and Smith divisor
via all36 two-by-two minors. Only afterward it enumerates the small physical
box [-4,4]^4 through energy18 for the main input, as an independent minimum
reference. That enumeration is not used to construct the lower proof.
Corrupt energy coverage, Bezout data, and a polynomial coefficient must be
rejected; the originals remain unchanged.

This is an exact integer-interval proof DAG with shared degree-at-most-four
identities and Euclidean certificates. No flat SA representation or SA degree
claim is made. Its bound is polynomial in numerical B, not in log(B), and
Gaussian PID arithmetic is essential. Existing integral/Hermitian covariance
formulations are prior theory; the new artifact acquires and checks the
bounded energy/correlation and divisibility proof from the input.
