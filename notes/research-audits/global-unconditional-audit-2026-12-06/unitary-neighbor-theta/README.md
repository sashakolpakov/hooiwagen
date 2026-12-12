# Exact theta section by batching coordinate choices

The frozen main run computed the degree-32 unitary neighbor's theta coefficients
through energy four as

    [1, 0, 0, 1024, 73152].

It certifies squared minimum 3 and returns the directly checked witness
-1-X^3+X^17. The solver received only n=32, p=193, r=94 and B=4. It read no
stored basis, shortest shell, minimum or short-vector hint, and did no full-vector
enumeration in degree 32. Core time was 0.0745 seconds and whole-process time
0.137 seconds, below the predeclared 30-second cap.

All five independent controls passed. Their direct physical enumeration visited
2,885 recursion nodes and 1,445 physical leaves in total, testing membership by
the p^2 ideal conditions. The three Gaussian cases returned [1,4,4]; the two
quartic cases returned [1,8,24]. There were no failures or timeouts. These controls
are recorded independently of the counting-DP implementation.

## Arithmetic filter

For U=P/bar(P), P=(p,X-r), the overideal bar(P)^(-1) has p fractional residue
cosets modulo the coefficient lattice. Set v_j=n^(-1)r^j modulo p. The vector v
is the evaluation idempotent at r^(-1). For a nonzero residue t, let a_j be the
centered representative of t v_j. Then

    k0 = sum a_j^2/p is an integer,
    p*q(a/p+u) = k0 + sum_j (p*u_j^2+2*a_j*u_j).

For t nonzero, integer total energy is equivalent to membership in U. This
equivalence is specific to this unitary neighbor; it is not a replacement for
membership in an arbitrary ideal or graph. Centering a makes every coordinate
cost nonnegative, permitting exact truncation at pB-k0.

Before running its DP, the implementation checked this identity for all nonzero
t against the direct p^2 membership condition. If R is the Hensel lift of r and
c=A(R)/p modulo p, where A has coefficient vector a, then it verified

    k0 = (2t/n)c modulo p,
    2a_j = (2t/n)r^j modulo p for every j.

Since 2t/n is nonzero, these constant and linear coefficient identities establish
the equivalence for every integer shift u. It also checked vanishing at all
other required split roots. For the main run this charged 5,952 split-root,
192 constant, and 6,144 linear-coefficient checks.

Scalar rotation acts on t by multiplication by r^(-1). Every nonzero orbit has
2n members, with identical complete energy counts. The main run used exactly
three representatives, t=1,2,4. Its contributions were:

| Coset | Multiplicity | Counts through energy 4 |
| --- | ---: | --- |
| Integral ideal P | 1 | [1,0,0,192,2944] |
| t=1 | 64 | [0,0,0,9,534] |
| t=2 | 64 | [0,0,0,0,139] |
| t=4 | 64 | [0,0,0,4,424] |

The integral coset is handled separately by the exact energy/syndrome DP for
sum u_j r^j=0 modulo p. Its counts are never multiplied by 2n; the origin occurs
once. Every nonzero-coset DP carries only accumulated energy, using the arithmetic
filter to enforce membership at the end. This batches coordinate choices with
the same cost instead of listing physical vectors.

## Work and scope

The main run processed 28,282 DP states, created 29,593 states/predecessors, and
considered 110,225 transitions. Of these, 56,419 updated counts and 53,806 were
rejected by the cap. The largest layer had 643 states. All scalar-orbit processing,
coordinate options, arithmetic checks and per-coset counts are in `results.json`.
`freeze.json` records the code, fixture and protocol hashes from before the run.

With numerical parameters p and B, the simple implementation takes
O(p n^2 + p^2 B sqrt(B) + n p B sqrt(B)) arithmetic work, up to harmless B=0
adjustments and primality validation. Count bit lengths are polynomial in
n log(B+2)+log p. Keeping predecessors uses O(n p B) memory. These are numerical
parameter bounds: p or B can be exponentially large in their written bit size.
The result does not establish unrestricted quasipolynomial SVP or handle arbitrary
ideal classes, general Hermitian metrics, or multiple prime modifications.

Earlier code already used signed scalar orbits of centered cosets and syndrome
decoding for finite-index neighbors. The new implemented step here is the exact
integer-energy membership filter in nonzero unitary-neighbor cosets, combined
with a complete truncated counting DP and witness reconstruction. The prior
generic graph failures remain unchanged.

Run `python3 -B run.py` from this directory only to intentionally regenerate
the frozen panel. The solver API is `solver.theta(n,p,r,B)`; it returns a complete
theta section, and certifies a minimum only if a nonzero coefficient occurs
within the cap. Its output witness is checked by exact rational energy and
direct p^2 ideal membership. No incomplete or timed-out run is accepted.
