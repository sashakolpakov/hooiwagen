# Concrete batching opportunity in the degree-64 replay

This is an exact implementation proposal, independently checked with the proof
auditor. No new degree-64 performance run was made, and no original replay or
failure was replaced. The primary new experiment remains the frozen degree-128
large-prime event assessment in [README.md](README.md).

The supplied [degree-64 replay](../../dyadic-single-row/half-class-coupling-replay/RESULTS.md)
counts 254,841,936 DFS nodes for the U_E corner through energy 5. Almost all of
these nodes come from the **zero envelope coset**, not from acquiring fractional
cosets. In that coset `enumerate_lifts` visits every integer coefficient vector
in the ordinary Euclidean ball, because the syndrome is tested only after a
node has been reached. A vector's support, signs, and magnitudes determine one
path, so the node count is exactly the ball cardinality, including zero.

In dimension 64, through energy 4 this is the source's 10,507,649 nodes. The
new grade-5 vectors consist of five coefficients ±1, or one coefficient ±2
and one different coefficient ±1. Their count is

    2^5 binomial(64,5) + 4*64*63 = 244,000,512.

The zero coset therefore contributes **254,508,161 nodes**, leaving just
**333,775** nodes for all fractional cosets in the U_E run. More than 99.8% of
this particular DFS work is an ordinary integral-syndrome counting problem.
The arithmetic comes directly from the unique-path loop in
[check.cpp](../../../../code/research-audits/dyadic-single-row/half-class-coupling-replay/check.cpp);
it does not infer a runtime percentage, and it does not re-enumerate the ball.

## First implementation to try: aggregate the zero coset

For U_E=(valuations 1,−1,−1,1 at 9,248,200,57), the integral part is
P_9 P_57. Maintain the exact table

    D_j[e,z1,z2] = number of prefixes (u_0,...,u_(j−1))
                   of energy e and evaluations z1,z2 modulo 257.

Start D_0[0,0,0]=1. For coordinate j and every integer u with e+u²≤5,
add to D_(j+1)[e+u²,z1+u*9^j,z2+u*57^j], reducing syndromes modulo 257.
Read D_64[e,0,0]. This is the existing exact syndrome-DP operation applied to
the actual expensive part of the new replay. It computes all zero-coset theta
coefficients through 5 without traversing all 254 million physical vectors.

There are at most 6*257²=396,294 table cells per layer. A literal dense update
visits at most 64*6*257² cells and tries at most five values of u per cell;
skipping zero counts and impossible energies reduces this bound. Count-bit
cost, allocation/clearing, all update attempts, and witness reconstruction must
be included in any comparison. The state count is numerical in 257², so this
does not address the large-prime gap or prove quasipolynomial complexity.
No empirical speed advantage has yet been measured here.

The remaining 333,775 fractional DFS nodes can initially be left intact. This
hybrid targets the measured workload more directly than replacing every small
fractional search with a larger generic DP. A full replacement of `check.cpp`
also needs its fixed-Hermitian-profile tests; scalar theta tables alone do not
count representations of the two prescribed autocorrelation profiles.

## Further exact reduction for nonzero two-pole cosets

Let the two negative sites be s1,s2 and the positive sites their reciprocals.
They are disjoint. Use the source's **unnormalized** amplitude convention

    c_j = a1*s1^(−j) + a2*s2^(−j)  (mod p),

with each c_j centered and x=c/p+u. Evaluate at Hensel lifts of the positive
roots modulo p², and put

    z_i = c(s_i^(−1))/p + u(s_i^(−1))  (mod p).

The envelope already ensures these divisions are integral. Membership in the
unitary ideal is exactly z1=z2=0. Parseval over all lifted roots gives

    sum_j c_j²/p = 2*(a1*c(s1^(−1))/p + a2*c(s2^(−1))/p)  (mod p).

Indeed the negative evaluations are n*a_i modulo p, their positive partners
are divisible by p, and every other paired product vanishes modulo p². The
two orientations of each conjugate pair cancel the normalization factor n.
Adding the cross term of c/p+u therefore yields

    q(x) = (2/p)*(a1*z1+a2*z2)  (mod Z).

For a1≠0, retain the single syndrome z2 and the scaled cost

    C = sum_j (p*u_j² + 2*c_j*u_j).

At the end, z2=0 and k₀+C divisible by p force z1=0, where
k₀=sum c_j²/p. For a1=0,a2≠0 swap the roles. The inactive site's syndrome
still must be retained when exactly one amplitude vanishes. The all-zero
coset has no useful character and requires both ordinary syndromes.

All coordinate costs are nonnegative because c_j are centered. This permits
an exact counting DP in (cost, one syndrome), with at most
(pB−k₀+1)*p states per layer, rather than (pB−k₀+1)*p². The state merges are
valid even on prefixes: a cost residue and the retained syndrome determine
the omitted syndrome by the same identity, with unprocessed u_j set to zero.
This is an exact factor-p state reduction for that DP representation. It is
not a proof that the resulting DP beats the source's small fractional DFS.

For the double-pole product (P_9/P_200)², the relevant additive quotient is
Z/p². A unit amplitude lets energy integrality enforce the full positive
valuation by itself. A nonzero p-divisible amplitude leaves p possible
defects. The appropriate formulation is a cost-compatible fiber of the full
syndrome group; a character Z/p²→Z/p need not split, so one must not silently
replace it with two independent F_p coordinates.

These are concrete batching opportunities for bounded canonical unitary
examples. The centered amplitude acquisition still has p² classes here;
neither the one-syndrome reduction nor the integral zero-coset DP removes
dependence on numerical ideal index for unrestricted inputs.
