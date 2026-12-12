# Exact norm-integrality gate for a supplied split-prime unitary neighbor

The proposed replacement of the finite Fourier contraction is correct for dyadic n≥2, a completely split odd prime p, and a specified primitive 2n-th root r modulo p. It computes the canonical coefficient theta series of U=P/Pbar, P=(p,X−r), using exact integer dynamic programming. Its cost still depends polynomially on the numerical prime and the numerical energy cap; it does not give the unrestricted acquisition bound.

## Membership and the norm gate

Choose integer lifts v_j of n^{-1}r^j modulo p. Evaluating their polynomial at any root s of X^n+1 modulo p gives

    v(s)=n^{-1} Σ_{j=0}^{n−1}(rs)^j.

This is one at s=r^{-1} and zero at every other root. Since n≥2, r and r^{-1} are distinct. Thus v is the residue idempotent at Pbar. Every point of Pbar^{-1} has the unique form tv/p+w, with 0≤t<p and w∈Z^n.

Let rho lift r to a root modulo p² and put c=v(rho)/p modulo p. This is defined because v(r)=0. The ideal pU has valuation two at P, zero at Pbar, and one at every other place above p. Hence

    tv/p+w ∈ U  iff  w(r)+tc=0 mod p.

The other required valuation conditions are already enforced by the residue idempotent. Equivalently, the numerator must vanish at rho modulo p² and at every root other than r^{-1} modulo p.

Now q_0(v) is divisible by p. The finite trace identity modulo p² is

    n q_0(v)=Σ_s v(s)v(s^{-1}),

where s ranges over all Hensel-lifted roots. Every term except the r and r^{-1} pair vanishes modulo p²; those two terms each equal pc modulo p². Therefore

    q_0(v)/p = 2c/n mod p,
    <v,w> = w(r)/n mod p.

It follows that

    p q_0(tv/p+w)
       = (2t/n)(tc+w(r)) mod p.

For t≠0 the factor 2t/n is invertible. Thus the squared coefficient norm is an integer exactly when the point belongs to U. For t=0 the norm is automatically integral, and membership still requires w(r)=0. This exceptional fiber must retain the ordinary ideal-P syndrome condition.

## Centered dynamic programming

For each nonzero t, center a=tv modulo p in [−(p−1)/2,(p−1)/2]^n and put k_0=Σ a_j²/p. Isotropy of the residue line makes k_0 an integer. Every point in this residue fiber is x=a/p+u with u∈Z^n, and

    q_0(x)=(k_0+Σ_j d_j(u_j))/p,
    d_j(u)=p u²+2a_j u.

Each d_j is a nonnegative integer, and is positive when u≠0: centering gives d_j(u)≥p u²−(p−1)|u|≥|u|. Thus a cap B is enforced by a single nonnegative integer cost at most pB−k_0. If that cap is negative, the fiber is empty. Otherwise the product of one-coordinate cost polynomials, truncated at that cap, counts every affordable integer u exactly once. Retain only exponents for which k_0+cost is divisible by p. The preceding norm gate proves that these and only these words belong to U.

Coordinate options can be bounded exactly by the quadratic inequality d_j(u)≤pB−k_0. The simpler range |u|≤floor(sqrt(B))+1 is also safe because |a_j/p|<1/2. Nonnegative costs justify every intermediate truncation. A predecessor for an occupied cost reconstructs x=(a+pu)/p with exact rational coordinates. No syndrome coordinate is needed in a nonzero fiber.

At t=0, ordinary energy and the residue Σ_j r^j u_j modulo p suffice. Keep residue zero. Its counts already include every integral word in P and include the origin once.

## Rotations and multiplicities

Multiplication by X sends the residue label t to r^{-1}t. Its action on nonzero labels is free with orbit length 2n. It is a signed coordinate permutation and maps centered representatives to centered representatives exactly. Thus each of the (p−1)/(2n) nonzero residue orbits needs only one cost DP; multiply its complete counts by 2n. Every physical root orbit meets that chosen residue fiber once, so there is neither overcounting nor a stabilizer correction.

The multiplier 2n applies only to these nonzero residue-orbit counts. The t=0 syndrome-DP output is already complete and must not be multiplied again. A witness from one nonzero representative is already a genuine U vector; scalar rotations recover the other corresponding fibers if wanted.

## Scope

All calculations above use the coefficient metric and an explicitly supplied split-prime chart. They do not apply unchanged to arbitrary Hermitian metrics, products with a large total residue index, or a marked Gram whose required neighbor chart has not been acquired. With straightforward dense tables, a representative uses O(n·pB·sqrt(B)) arithmetic operations and the number of representatives is proportional to p/n. The zero-fiber DP has the same polynomial dependence on the numerical modulus. Integer coefficient bit lengths are controlled by the number of bounded coordinate choices. The construction therefore prices a concrete theta aggregate exactly; it does not remove the large-prime bottleneck.

## Independent degree-32 replay

The [independent all-coset checker](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-theta/independent_check.py) processes all 193 residue fibers at n=32, p=193, r=94, B=4. It imports neither solver, uses no orbit quotient, and stores both accumulated cost and the direct evaluation syndrome. Selection uses the p² ideal membership condition; integral energy is checked only after that selection. It independently reproduces theta coefficients [1,0,0,1024,73152] in about 0.95 seconds with 2,192,467 transition attempts. The zero fiber contributes [1,0,0,192,2944]; the nonzero fibers contribute [0,0,0,832,70208]. The returned minimum witness also passes direct ideal membership and has integral coordinates in the archived rational basis from experiments/nonfree_input.json. [Exact independent results](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-theta/independent_results.json).
