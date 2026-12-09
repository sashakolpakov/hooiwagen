# A quadratic quartic-tag division and its exact-score ray test

Analytical continuation, 2026-12-09. Socratic peer derived the pi^8 correction; proof auditor checked the n=8 boundary. Results auditor independently checked the circle-product bound used in the concrete ray test. This is an explicit three-column overmodule and a test of one resulting ray, not a complete mixed-module theorem. All four FULL private saved-copy reviews (root, proof auditor, Socratic peer and results auditor): PASS. All four FULL final repository-copy reviews: PASS.

## 1. The local correction, including the smallest dimension

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=O_K, pi=1-zeta_(2n), tau=sigma_(-3), and W=x^3 tau(x). Use power-basis coordinates x_1,...,x_n on R and the score S=sum i x_i. Let q_* be a positive Hermitian rational quadratic form, INTEGER-VALUED on R, with q_*(x)=sum x_i modulo2. The canonical coefficient energy and the growing-tower energy in Section4 have this property. Work on the unbounded original source S=s for an EVEN integer s, optionally restricted by an odd-prime energy congruence. Fix an ODD integer B.

Since v_pi(2)=n, the quotient R/pi^8 has characteristic two. Write x=sum_(j=0)^7 a_j pi^j with a_j in F_2. The formal binomial expansion gives

    tau(pi)=pi+pi^4+pi^5 mod pi^8,
    tau(x)-x=a_1(pi^4+pi^5)+a_3(pi^6+pi^7) mod pi^8.    (1)

In a unit stratum a_0=1, the cubic through degree three is 1+a_1 pi+(a_2+a_1)pi^2+(a_3+a_1)pi^3. Multiplying it by the difference in(1) and adding x^4 cancels the pi^4 and pi^5 terms and gives

    W=1+c(pi^6+pi^7) mod pi^8,
    c=a_3+a_1a_2 in F_2.                               (2)

The score satisfies S modulo2=a_0+a_1. On the even-score source a nonunit therefore has a_0=a_1=0, so x is divisible by pi^2, W by pi^8, and q_* by2, hence by pi^8. For a unit, q_* is odd and differs from1 by a multiple of2. Thus Z=(W-q_*)/pi^6 is integral and Z=c(1+pi) modulo pi^2 on both strata, with c=0 in the nonunit stratum. This argument includes n=8: discarded multiples of2 have valuation at least8, and after division by pi^6 still vanish modulo pi^2.

Since 1+pi=zeta modulo pi^2 and B-1 is divisible by2, define

    Z_B=(W-q_*+B-1)/pi^6,
    P_B(q_*,W)=Z_B(Z_B-zeta)/pi^2.                     (3)

The shift (B-1)/pi^6 vanishes modulo pi^2, so Z_B is zero or zeta modulo pi^2. Therefore P_B is dyadically integral throughout the source. At every odd prime its denominators are units. It is consequently R-valued on the entire original even-score source, independently of the odd-prime congruence. Its total q_*/W degree is two and physical degree is at most eight. All displayed coefficients have polynomial written height in n, the supplied q_* and log(2+|B|).

## 2. The actual grade image, its index and its reader

On a certified positive-radius grade reference q_*=B,S=s put Y=(W-1)/pi^6. The actual image of(3) is G=Y(Y-zeta)/pi^2. No holomorphic W-polynomial identity is created on this one-score Hermitian sphere, by the elementary projection argument in the [norm-family note](QUARTIC_AFFINE_NORM_FAMILY_LINEAR_RANK.md). Both 1 and Y have global integral lifts on the even-score source, so the explicit image overmodule

    M=R{1,Y,G}

is acquired by the displayed formulas. It contains R{1,Y,Y^2}, since Y^2=pi^2 G+zeta Y. These polynomials are independent, and their triangular determinant ratio is pi^(-2), giving ordinary index N(pi^2)=4. For any same compatible coefficient metric, the normalized squared ambient determinant-scale ratio is therefore 4^(-2/(3n))=2^(-4/(3n)). This is a determinant calculation, not a radius multiplier or a first-slope improvement.

The universal residue-field correction Y(Y-1)/pi is also in M, because Y(Y-1)/pi=pi G-Y. Relative to R{1,Y,Y(Y-1)/pi}, the additional index is only N(pi)=2. The extra division uses the two-value image modulo pi^2, not merely integrality of an unrestricted Y. No claim that M is the COMPLETE degree-two coefficient image is made.

The zero set of G has only the two tag proposals W=1 and W=1+zeta pi^6. The tracked exact quartic inverse lists all original preimages of each proposed tag, with the original ideal, energy, score and cap filters applied afterward. Its polynomial written-height cost and all false proposals are retained. This is a fully priced supplied-ray reader; integrality and the extra index alone do not prove that the ray passes a continuous norm test.

## 3. A circle-product estimate for the candidate ray

For a complex scalar t put f_t(u)=t-u(1-u)^6. For every |u|=1,

    |f_(-2)(u)|>=1.                                    (4)

To verify this, write u=exp(i theta) and Rtheta=64 sin^6(theta/2). Then f_(-2)(u)=-2+Rtheta exp(4i theta). If Rtheta is outside[1,3], its modulus is at least |Rtheta-2|>=1. Inside that interval, cos theta=1-2(Rtheta/64)^(1/3) is between1/4 and1/2. Thus cos(4theta)=8cos^4(theta)-8cos^2(theta)+1<=17/32, giving |f_(-2)|^2>=Rtheta^2+4-(17/8)Rtheta>=735/256>1. This proves(4) without a numerical root calculation.

If |t+2|<=3/4, then |f_t(u)|>=1/4 on the circle. The derivative of u(1-u)^6 has modulus at most64+6*32=256 there. Consequently theta -> log|f_t(exp(i theta))| is Lipschitz with constant at most1024. For m equally spaced circle points with any offset, comparison on intervals of length2pi/m bounds the difference between their mean and the circle integral by2pi*1024/m<8192/m.

The circle mean is at least log|t|. Indeed f_t has leading coefficient of modulus1 and constant term t, so its factored-polynomial Jensen formula is the sum of log max(1,|r_j|), at least the sum of log|r_j|=log|t|. For m=n/2 the relative conjugates zeta_h, h in Gal(K/Q(i)), are precisely the equally spaced roots of u^m=i. Therefore

    (1/m) sum_h log|f_t(zeta_h)|
                    >=log|t|-16384/n.                  (5)

Only this elementary fixed-degree estimate is used below. It is not a general norm-family optimization or a claim about other coefficient combinations.

## 4. Failure on an uncalibrated first-energy score sphere

Use either the canonical coefficient metric on R, with B=1, or the published growing tower F_2=1, F_j=(4+zeta_(2j))F_(j/2), with q_*(x)=q_0(F_n x) and B=mu=17^(log_2(n/2)). The tower has first shell exactly the signed power-basis vectors and mu/g=Theta(n^log_2(17/16)), as proved in the tracked source below. Its q_* is integral and has the required parity: F_n maps to1 in R/pi, while q_0(y)=sum y_i modulo2. Thus Section1 applies. Both B values are odd.

Take the allowed coarse score S=sum i x_i and its least first-shell score s=-n, attained by x0=-e_n. The positive-radius real reference is X={q_*=B,S=-n}. Since i e_n=-e_(n/2), let

    z=(3-4i)/5,       x=-z e_n.

Hermitian invariance and |z|=1 give q_*(x)=B. Also S(x)=-[(3/5)n+(-4/5)(-n/2)]=-n. This distinct real point proves the reference has positive radius. Since tau fixes Q(i) and W(e_n)=1, W(x)=z^4. The point need not be an original integral word: it is a witness for the continuous test on the acquired reference.

Set t=z^4-1. Direct rational algebra gives |t|=48/25 and |t+2|=14/25<3/4. At this point the image in Section2 is

    G(x)=t[t-zeta(1-zeta)^6]/pi^14.

For sigma fixing Q(i), t is fixed; the remaining embeddings give conjugate values. Also N_(K/Q)(pi)=2. Applying(5) yields

    |N_(K/Q)G(x)|^(1/n)
        >=|t|^2 exp(-16384/n)/2^(14/n)>81/64>1
          for every dyadic n>=2^16.                    (6)

For the last explicit bound use |t|>3/2, exp(-16384/n)>=1-16384/n>=3/4, and 2^(14/n)<4/3. No execution or unspecified convergence threshold is hidden in(6).

Thus this displayed quadratic-W ray fails even the sharp joint continuous field-norm test on the uncalibrated score sphere at the TRUE first energy, on a family whose normalized minimum grows. Every positive power fails at the same point. In particular it cannot pass the stronger separated-embedding test there. This says nothing about another linear combination in M, complete higher-degree acquisition, extra mixed L/W terms, or a proper cap that excludes this phase point. It is a concrete failure of division alone to supply the desired geometric margin.

## 5. Prior credit and exact scope

The [four-column image proof](DYADIC_FOUR_COLUMN_ENERGY_IMAGE.md) supplies the pi^7 predecessor and the even-score degree-one lift. The present calculation goes one further residue level and one degree higher, introducing W^2 outside that four-column rectangle. Integer-valued corrections from restricted unit images are an existing mechanism; the tracked [AFFINE_UNIT_NORM_ACTION_SCOPE](AFFINE_UNIT_NORM_ACTION_SCOPE.md) explicitly separates exact image arithmetic from implicit/global search. This note does not claim a new general closure algorithm.

The family and its original minimum are proved in [GROWING_TOWER_SPHERE_FAILURE_AND_CALIBRATED_CAP_CAPTURE](GROWING_TOWER_SPHERE_FAILURE_AND_CALIBRATED_CAP_CAPTURE.md). Its known-center proper-cap success is consistent with(6), which uses the different full exact-score reference. The complete supplied-tag reader is [ROTATION_INVARIANT_QUARTIC_TAG](../../ROTATION_INVARIANT_QUARTIC_TAG.md). No new original minimum, complete coefficient module, universal gain or unknown-center acquisition is claimed.

All four FULL private and final repository-copy analytical reviews, plus the exact README integration: PASS.
