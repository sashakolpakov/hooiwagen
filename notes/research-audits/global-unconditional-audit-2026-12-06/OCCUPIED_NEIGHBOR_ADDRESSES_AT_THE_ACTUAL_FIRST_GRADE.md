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

## All defined addresses of the prime-neighbor map

A written collision gives an original word. Let \(h\ne I\) be a rational isometry congruent to \(I\) modulo four over the rationals with odd denominator, with commensurability index \(d=[hL:hL\cap L]\). Put \(S=L\cap\operatorname{im}(h-I)\), \(r=\operatorname{rank}S\). The lattice \((h-I)L\) has index \(d\) over its intersection with \(L\), and that intersection lies in \(4S\). The projection of \(L\) onto the moving space is \(S^\#\) by unimodularity, and the singular values of \(h-I\) are at most two. Comparing covolumes gives \(\det\operatorname{Gram}(S)\le d/2^r\), so \(2^r\le d\). A rank-one reflection would have \(\operatorname{tr}(h-I)=-2\), hence \(r\ge2\). HNF and LLL on \(S\) give a nonzero original word of grade at most \(2^{(r-1)/2}d^{1/r}/2\le\sqrt{d/2}\) in polynomial bit time. Two distinct acquired maps of index at most \(c\) agreeing modulo four therefore yield a word of grade at most \(c/\sqrt2\) by taking their quotient. For the odd-prime neighbor map on an indecomposable lattice, a principal-two arrow between distinct addresses cannot be an involution, since it interchanges the two unimodular extensions in the prescribed order. Its nonidentity square is principal-four of index at most \(c^2\), so at \(c=\mu\) every defined address is fixed. [Prime-neighbor arrows and their two extensions](PRIME_NEIGHBOR_PAIRING_AND_EXTRA_SIGN_FIXED_POINTS.md)

There are polynomial-bit ordinary integral unimodular inputs with \(\mu=p\), \(p/N\to27/500\) for odd primes \(p\), for which **exactly \(N\) addresses are defined** at \(p\). Take \(L=p^{-1/2}\{z\in\mathbb Z^N:z\bmod p\in C\}\) for a uniform self-dual code in split rank \(N\), the nearest multiple of four to \(500p/27\). A nonzero residue has membership probability at most \(p^{1-N/2}\). Covering the integer points of norm at most \(p\) by unit cubes bounds the expected number of nonframe words through grade \(p\) by \(p^{1-N/2}\operatorname{vol} B_N(p+\sqrt N/2)=\exp(-\Omega(N))\). Thus some inputs have exactly the coordinate frame as their first shell. The Hermite bound \(\gamma_r<0.104r\) at large rank, and \(\gamma_r\le r\) for \(r\le(\log p)^2\), exclude determinant-one summands of rank at most \(N/2\) and determinant-\(p\) sections of ranks \(2,\ldots,N/2\). Each defined fixed address consequently has a rank-one atom in its two-atom decomposition. Formula (1) and the frame shell give its uniform probability at most \(Np^{2-N}\). [Low-index orthogonal cuts](../dyadic-single-row/LOW_INDEX_UNMARKED_ORTHOGONAL_CUTS_AT_A_LINEAR_MINIMUM.md) · [Cohn and Zhao, equation (1.1)](https://arxiv.org/html/1212.5966#S1)

The same family controls every fixed polynomial range of trial primes \(c\le N^A\). For an index-\(c\) principal-two isometry the covolume argument at modulus two bounds the moving Gram determinant by \(c\), for either sign. Its square has moving rank at most \(2\log_2 c\) by the modulus-four bound. One sign therefore has moving rank \(r\le N/2+O_A(\log N)\). The same Hermite estimates force \(r\le\lfloor A\rfloor\) at large \(N\). In each positive bounded rank, an LLL basis satisfies \(\prod_i q(b_i)\le O_A(c)\). Binning its grades dyadically and packing the possible basis words gives at most \(\operatorname{poly}_A(c)e^{O_A(N)}(c/\mu^r)^{N/2}\) sections. The map on each section has only \(c^{O_A(1)}\) possible matrices by its bounded Gram entries and denominator dividing \(c\). A map determines its address \(L\cap h^{-1}L\). Dividing by the \(c^{N-2}\) lower bound on addresses gives uniform defined probability \(\exp(-\Omega_A(N\log N))\) throughout \(\mu\le c\le N^A\). Below \(\mu\) the rank-one reflection would have grade \(c\), and the higher bounded ranks violate the Hermite bound. This comparison prices uniform isotropic addresses on ordinary inputs. Finding a favorable map or preparing a different conditional law requires its own algorithm.
