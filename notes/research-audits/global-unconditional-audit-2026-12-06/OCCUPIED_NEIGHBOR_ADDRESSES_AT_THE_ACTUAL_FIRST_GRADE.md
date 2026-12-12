# Occupied neighbor addresses at the actual first grade

Analytical note, 10 December 2026. This quantifies the specific uniform-address preparation in the [common-action construction](COMMENSURABLE_SHORT_LINES_AND_COMMON_ACTION_CLASS_STATES.md). It is not a lower bound for arbitrary quantum algorithms or for input-dependent nonuniform address generation. No mathematical program or experiment is used.

Let L be an integral unimodular lattice of rank N>=3 and let its squared minimum be an odd integer c>=3. For each primitive isotropic cyclic line A of order c in L/cL, use the integral neighbor J_A=cL+Za with metric b/c. An address is occupied if J_A has a unit. Write M for the number of valid addresses and W for the number of occupied addresses.

Every first vector is primitive in L and gives a unit in its own address. Conversely every neighbor unit is an original first vector. There is exactly one opposite unit pair at each occupied address. Indeed distinct nonopposite units x,y of an integral positive lattice are orthogonal. Both are primitive original first vectors, so their residues generate the same cyclic line. Choose an integer a with x-a y in cL and |a|<=c/2. Then z=(x-a y)/c is a nonzero original lattice vector and

    q(z)=(1+a^2)/c < c,

contradicting the minimum. Therefore W is exactly the number of opposite first-vector pairs.

Two elementary bounds for W are useful. Packing disjoint open balls of radius sqrt(c)/2 around all first vectors and zero inside the ball of radius 3sqrt(c)/2 gives

    2W+1 <= 3^N.

Alternatively choose one representative x from each opposite pair. For each such x the polynomial

    P_x(Y)=product_{j=-c+1}^{c-1}(b(x,Y)-j)

vanishes at every other representative and is nonzero at x. Integrality and strict Cauchy-Schwarz justify the list of roots. These polynomials are linearly independent upon evaluation on the representatives. The dimension of ordinary polynomials of degree at most 2c-1 in N variables gives

    W <= binom(N+2c-1,2c-1).

For each odd prime p dividing c, the nonsingular quadratic form modulo p in dimension at least three contains a hyperbolic plane. Choosing its first coordinate nonzero gives at least (p-1)p^(N-2) nonzero isotropic vectors. Every such vector has nonzero gradient and has p^(N-1) lifts per additional p-adic digit. Chinese remaindering yields at least

    c^(N-1) product_{p|c}(1-1/p)

primitive isotropic vectors modulo c. Every cyclic line has exactly phi(c) generators, hence M>=c^(N-2). The resulting uniform occupied-address mass obeys

    W/M <= min((3^N-1)/2, binom(N+2c-1,2c-1))/c^(N-2).   (1)

This is a success-probability bound for the stated uniform state and occupied-address measurement. It does not apply to an arbitrary source-dependent state. For fixed c=3 the polynomial bound in (1) is exponentially small in N; for c>=4 the packing bound is exponentially small whenever c is fixed, and for c growing polynomially with N it is exp(-Omega(N log N)).

The conclusion survives the specific canonical-representative preparation in the [all-layer companion](CHOSEN_CENTRAL_CHARACTERS_AND_CANONICAL_ADDRESS_GROUPOID_CONVERSION.md). Its identity-congruent address classes have at most F=c^{O(log c)} members. Occupancy is constant on a full isometry class of K_A: in the original metric J_A=c K_A#, so an isometry of K_A transports precisely its neighbor units. Passing from all addresses to one representative per such class multiplies a full isometry-class probability by a factor between 1/F and F. Thus its occupied mass is at most F times (1). For 3<=c<=N this still tends to zero exponentially, and is super-quasipolynomially small in the polynomial-growing c regime.

This does not invalidate coherent equation formation, finite-fiber normalization, the common tensor representation, or recovery from a successful address. It identifies the next requirement for this particular route: an actual operation changing the class distribution with a proved favorable-event probability, or an extraction that does not require measuring an occupied address. Coherence alone is not being replaced by an assumed uniform sampling rule.
