# A signed injective encoder preserving the orbit recession gate

Research audit, 2026-12-09. Root proposed the two-anchor Fourier correction and opposite-sign encoder; Socratic peer checked the constants, acquisition and bounded-value decoder. All four FULL private saved-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. All four FULL final repository-copy reviews also PASS; the mathematical body and citations are frozen. No mathematical execution is used.

## 1. Reference, Fourier readings and the obstruction being repaired

Use the Euclidean coefficient reference of [AFFINE_ORBIT_BALL_READING_PROJECTION](AFFINE_ORBIT_BALL_READING_PROJECTION.md): n>=4 is dyadic, K_field=Q(zeta_(2n)), q0(z)=sum_j z_j^2, b=(1,...,1)/2 and the all-orbit oriented region is O=b+K. A vector d belongs to the CONE K exactly when d_j=h_j-h_(j+1), h_0=0,h_n=r>=0 and 0<=h_j<=r. Every nonzero K vector has r>0. Let the supplied real Fourier reading span consist of conjugate pairs of antiperiodic modes zeta^n=-1, of rank f, and assume epsilon=f/n<1/4. Its orthogonal projector P has P_jj=epsilon and |P_ij|<=epsilon. Write Q=I-P in Sections1--3; this Q is a PROJECTOR, not the later isolation quadratic.

The positive-base reading ell_+(z)=sum_(j=0)^(n-1) M^j z_j, M>=1, kills the recession gate even without Fourier readings. Indeed for every d in K,

    ell_+(d)=sum_(j=1)^(n-1)(M^j-M^(j-1))h_j-M^(n-1)r
              <=-r.                                      (1)

We replace only its last sign. The following construction is deterministic, depends on the written reading span and a coordinate bound, and does not use a short word or its center.

## 2. Two explicit Fourier-annihilating directions

First set delta^(1)=-Q e_0/(2(1-epsilon)). Then delta^(1)_0=-1/2, and |delta^(1)_j|<=epsilon/(2(1-epsilon)) for j>0. Put h_0=0,h_n=1,h_j=1/2+delta^(1)_j internally and d^(1)_j=h_j-h_(j+1). It lies in the interior of K, has r=1 and obeys

    d^(1)_(n-1)<=-a1,
    a1=(1-2epsilon)/(2(1-epsilon))>0.                     (2)

For the second direction take J={0,n-1}, target t=(-1/2,+1/2)^T, c=(Q_JJ)^(-1)t and delta^(2)=Q E_J c, where E_J inserts the two coordinates. The diagonal of Q_JJ is 1-epsilon and its off-diagonal magnitude is <=epsilon. Strict diagonal dominance gives ||(Q_JJ)^(-1)||_infinity<=1/(1-2epsilon), hence ||c||_infinity<=1/(2(1-2epsilon)). The prescribed coordinates are exact, and outside J,

    |delta^(2)_j|<=epsilon/(1-2epsilon)<1/2.

Set h_0=0,h_n=1,h_j=1/2+delta^(2)_j internally and form d^(2). Here h_(n-1)=1, all earlier internal h_j are strictly between0 and1, and

    d^(2)_(n-1)=0,  d^(2)_(n-2)<=-a2,
    a2=(1-4epsilon)/(2(1-2epsilon))>0.                    (3)

Both deltas lie in the range of Q and therefore annihilate every selected Fourier mode. Since delta_0=-1/2, antiperiodic summation gives for both directions

    sum_j d_j zeta^j=(zeta-1)zeta^(-1)
                     [sum_(j=1)^(n-1)delta_j zeta^j-1/2]=0. (4)

Also |d_j|<=1 for both directions. All matrices, directions and constants lie in the one cyclotomic real field. The projector is acquired from the explicit Fourier rows, or their Gram inverse; no separate algebraic fields are joined.

## 3. The signed code and an acquired common-kernel direction

Choose an integer M>1+1/min(a1,a2), and define ell(z)=sum_(j=0)^(n-2) M^j z_j-M^(n-1)z_(n-1). By |d_j|<=1 and(2)--(3),

    ell(d^(1))>=a1 M^(n-1)-sum_(j=0)^(n-2)M^j>0,
    ell(d^(2))<=-a2 M^(n-2)+sum_(j=0)^(n-3)M^j<0.        (5)

Let u=ell(d^(1)) and v=ell(d^(2)), and put d=(-v d^(1)+u d^(2))/(u-v). The weights are positive and sum to one. Thus d is an INTERIOR K vector with r=1 and belongs to the common kernel of the Fourier readings AND ell. It is acquired by exact field operations at polynomial written cost; the coefficient heights are polynomial in n and log M. The same construction works at every embedding: conjugation permutes selected modes, preserves all projector bounds and both strict signs, and yields the corresponding common-field witness.

For f<=4 and dyadic n>=32, epsilon<=1/8, a1>=3/7 and a2>=1/3. Hence any M>=4n satisfies the strict sign condition. The new combined reading rank is f+1: ell is not in the Fourier row span because its values on the annihilating directions have opposite nonzero signs. In particular the quartic readings Re/Im(x), Re/Im(sigma_(-3)x), together with ell, have rank at most5 and satisfy the acquired recession gate at every embedding. Coincident Fourier modes only reduce f.

## 4. A genuine bounded-word encoder and exact supplied-value readout

Let the original arithmetic source be a written subset of Z^n, such as the fixed affine pole, whose original membership test runs in polynomial time in the original written data and candidate bit height. Supply a rational cap B0>0 and an integer H>=max(1,sqrt(B0)). Taking also M>2H+1 makes ell injective on the entire integer box [-H,H]^n: change the last coordinate sign and use uniqueness of bounded base-M digits. Explicitly the lowest digit is the unique integer in [-H,H] with the required residue modulo M; divide the difference by M and repeat, rejecting missing digits or a nonzero final quotient. Reverse the last sign. This costs polynomial bit time, not a scan over H or M. The code has n digits and coefficient bit height O(n log M).

Put V=H sum_(j=0)^(n-1)M^j, c0=V+1 and U=2V+1. On the WHOLE real cap q0<=B0, |ell|<=V, so 1<=c0+ell<=U. Choose the LEAST power of two E>=16U^2 and define the isolation quadratic

    Q_iso(z)=q0(z)+(c0+ell(z))^2/E.                       (6)

On the cap its perturbation is positive and at most1/16. At original integer words q0 is an integer, so Q_iso determines q0 by taking its floor. It then determines the POSITIVE integer c0+ell by an exact square test. Therefore Q_iso is injective on the bounded integer box intersected with the cap. For a supplied rational value a, compute q=floor(a), test whether E(a-q) is a positive integer square, subtract c0 from its positive root, decode the signed digits, and perform the original membership, q0<=B0 and exact Q_iso=a checks. Every false proposal is rejected; at most one word is returned. Costs are polynomial in n, log M, original source height and written value height.

For a supplied NONZERO univariate polynomial h in K_field[Z], rational candidate values are acquired as in [ISOLATED_QUADRATIC_VALUE_READOUT](ISOLATED_QUADRATIC_VALUE_READOUT.md): write h in a rational field basis, take the gcd of its nonzero Q[Z] coordinate polynomials, and list its rational roots. The constant-gcd case has no roots; otherwise at most deg(h) proposals are processed. Numerical degree, field dimension and original written heights are charged polynomially. This is a supplied-polynomial operation, not an acquisition of h or a passing relation. The new code's sign reversal changes none of that exact procedure.

The constants can be constructed using integer powering/comparisons. For f<=4,n>=32 take M=max(4n,2H+2), then the bit lengths of c0,E,Q_iso and the field witness are polynomial in n and log(H+1). If an original nonzero source incumbent has q0=C>=1, choose B0=2C. Its Q_iso<C+1/8<B0, while any source word with q0>B0 has Q_iso>=q0>B0. Grade preservation inside B0 shows that a global Q_iso-minimum over the declared nonzero source minimizes original q0. This is a correctness statement for an attained minimum, not its acquisition. The new integer lexicographic code may have exponentially small numerical first-value gap: no inverse-polynomial gap from a different coarse/fine random encoder is asserted.

## 5. Geometric consequence and precise remaining work

For the combined readings L=(Fourier,ell), the acquired d gives, at every B>=0,

    L(O intersect {q0=B})=L(O intersect {q0<=B}).          (7)

Indeed each reading fibre through an oriented ball point contains its entire ray z+t d, and energy continuously reaches B. This is the exact gate of the prior projection theorem, now proved for the stated INJECTIVE signed encoder rather than merely tested. On q0=B substitute Q_iso=B+(c0+ell)^2/E; polynomials in Q_iso and the quartic tag consequently depend on at most five readings. Original arithmetic representatives and their integrality at the selected grade remain in force before this geometric substitution.

Any additional restriction expressed solely in these readings has the same image on both sides of(7), by intersection with that reading condition. This includes a Q_iso cutoff after the displayed substitution. This SET statement does not automatically give a coefficient containing box for a proper cut: the inner-ball coercivity of the unsliced prior need not survive the cut. Existing cap/convex-search contracts and their conditioning costs must still be supplied. An extra arbitrary score not already in L can likewise destroy the recession gate; it is not silently added here.

This construction acquires the encoder and compatible geometric direction from the written input, without naming a minimum, but it does not acquire a uniformly passing integral polynomial, a capped value module, or a consistent pair of child labels. Numerical inverse gaps are not made cheap by polynomial bit height. The fixed affine pole and its Euclidean coefficient metric are the intended original-coordinate setting; an unrelated ideal basis or weighted metric is not substituted without transporting and rechecking the hypotheses.

Author FULL final repository-copy readback through(7), Sections1--5: PASS. All four FULL private and final repository-copy reviews, plus the exact README integration review, PASS. No mathematical execution is used.
