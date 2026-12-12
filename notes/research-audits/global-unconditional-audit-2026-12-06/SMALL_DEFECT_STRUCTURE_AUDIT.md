# Small defect: proved structure and the missing physical bound

This audit adds no experiment or unrestricted class decoder. The constructive
branches are the [known-hole decoder](KNOWN_HOLE_CLASS_BOX_DECODER.md) and
[Fourier acquisition](NEAR_TILING_FOURIER_CLASS_INVERSION.md). Their hypotheses
have not been established for every physical allocation box.

Let an injective binary box have charges g_1,...,g_r generating an odd finite
abelian group H. Put M=2^r, N=|H|=M+delta, and let T be the image complement.

## Exact interval structure

Let A_i be the image with digit i omitted. The full image is the disjoint
union of A_i and A_i+g_i. Direct intersection counting gives

    |A_i symmetric_difference (A_i+2g_i)|
      = |image symmetric_difference (image+g_i)|
      = |T symmetric_difference (T+g_i)| <= 2 delta.                 (1)

Indeed the intersection of the full image with its translate has size
|A_i|+|A_i intersect (A_i+2g_i)|. The pieces are disjoint.

Since ord(g_i) is odd, translation by 2g_i and by g_i have the same cyclic
orbits. No orbit is wholly contained in A_i, since A_i and A_i+g_i are
disjoint. A proper nonempty subset of a cycle has two boundary edges per
cyclic interval. Hence A_i is a union of at most delta intervals across all
these orbits. This bounds the number of endpoints; it does not acquire the
endpoints or control their relations for different i.

Every coset of <g_i> contains a hole: otherwise its odd cardinality would be
split into two equal pieces. Thus [H:<g_i>] <= delta. The stronger radix and
height conclusion for delta=1 is already proved in the linked Fourier note.

## Independent short relations do not yet give bounded coordinate loads

The parent agent's observation is correct. Set Lambda=ker(Z^r -> H), whose
determinant is N. Injectivity excludes nonzero relations in {-1,0,1}^r.
Its successive minima for [-1,1]^r are integers at least 2. Minkowski's
second theorem gives product_j lambda_j <= N. If delta < 2^(r-1), then
N < 3*2^(r-1), forcing every minimum to equal 2. Thus r independent relations
exist in [-2,2]^r.

This does not give a bounded total load on each coordinate. The sufficient
strengthening discussed with the peer is a fractional packing of nonzero
relations z^a with positive weights theta_a such that

    sum_a theta_a >= r-C log(delta+1),
    sum_a theta_a |z_i^a| <= C'  for every i.                        (2)

For physical named-prime charges, the existing cofactor-height bound is
sum_i |z_i| log N(P_i) >= c n, whereas the profile budget is
sum_i log N(P_i) <= n log K/2. Summing (2) would imply
r=O(log(delta+1)+log K). Neither (1) nor successive minima establishes (2).
This audit has no counterexample to (2), and makes no general hardness claim.

## Fixed-dimensional stability is insufficient as stated

The recently located preprint [Quantitative Hajós Theory and Sharp Stability
of Lattice Cube Tilings, Theorem 1.1](https://arxiv.org/html/2611.38251v1)
states a distance estimate with exponent 1/r, a dimension-dependent constant,
and a dimension-dependent small-energy threshold. Its statement does not
price these data uniformly in r or produce (2). Even exponentially small
overlap can become constant-sized after an r-th root. Consequently the stated
estimate alone does not justify rounding to exact low-load integer relations.
This is a scope check, not an independent verification or rejection of the
preprint.

The constructive next action is therefore direct decoding from acquired
sparse holes or signed multiplicity defects, with exact target verification.
A failed defect test remains unresolved, not an SVP exclusion. No frozen
artifact or prior outcome was changed.

## An exact preflight for every small periodic background

The following observation was independently derived by the parent, this
reviewer and the peer. In the [quotient-background method](QUOTIENT_BACKGROUND_CLASS_INVERSION.md),
let M be the total number of allocations, N=|H|, and let q_max bound the
allowed quotient orders. If

    N > 2 q_max M,

then every quotient of order q<=q_max has fiber size N/q>2M. Every acquired
quotient count M_c is at most M, so its nearest-integer average M_c/(N/q)
is zero. Consequently EVERY such background is identically zero and its
residual energy is C2=sum_h m(h)^2>=M. This can be certified by one integer
comparison, without enumerating any quotients. It rules out a small-residual
certificate from this entire bounded-quotient portfolio when M is too large.

For a generic example, take H=(C_p)^r, p odd, and the standard basis charges.
The binary box is injective, F=1, M=2^r and N=p^r. Small quotient backgrounds
can all fail this test even though inversion is immediate from the individual
group coordinates. Hence the preflight is a limitation of the declared
reference family, not a hardness result or evidence against other decoders.

Nor does that example automatically provide a difficult dyadic input. If
these charges are represented by named prime ideals and the physical height
bound applies, each order-p relation gives p log N(P_i)>=c n. The total norm
budget then implies r<=p log K/(2c). Fixed p is already inexpensive in the
physical regime. No family of difficult number-field instances is asserted.
