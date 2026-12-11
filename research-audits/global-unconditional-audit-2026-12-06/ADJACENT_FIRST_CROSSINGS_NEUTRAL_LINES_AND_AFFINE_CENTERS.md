# Adjacent first crossings, forced neutral lines, and affine centers

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

This note treats the actual one-coordinate half-phase Fourier law. It proves a paid first-crossing event, an exact limitation of diagonal joint metrics on that event, and an original-metric affine improvement when the carry is supplied or acquired. A nonzero carry need not be a coefficient root. The statements do not turn that carry into an observed register or presume a complete cold affine reader.

## 1. Actual source, scalar law, and centering convention

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], and let V be a written fractional R-ideal containing R. Use the coefficient norm q0(u)=Tr(u bar u)/n; its power basis is orthonormal. Write

    q=[V:R],   Q=q^(1/n),   g0(V)=Q^(-2).

Let H=V/R. The image of any one coefficient of H in Q/Z has the same order a: multiplication by zeta permutes coefficient positions up to sign. The order a and a true basis of H are acquired by exact rational arithmetic and integer normal forms. Every coefficient of an element of V has denominator dividing a.

For the half-phase gamma=1/2 in the constant coefficient, the Fourier output is represented by d=j, j modulo a. Its exact law is

    p_j=1/[a^2 sin^2(pi(j-1/2)/a)].                         (1)

For a=1 this is the point mass. The law follows by a geometric sum on the cyclic coordinate image; orthogonality on its kernel eliminates every other character. It is the actual law, including even a, not a random-offset mixture.

Choose the representatives c=j-1/2 modulo a in (-a/2,a/2]. Replacing c by c+a does not change the centered tag on V, because aV is contained in R. For a fixed unknown x in V, write its real coefficient vector as (x_i), and set

    S=q0(x),   t=max_i |x_i|,   [u]=u modulo R

with coefficients in [-1/2,1/2). Consider the two same-word tags

    y0=[c x],   y1=[(c+1)x].                               (2)

The second tag is a mathematical function of the same unknown x and the sampled c. Neither tag is a directly observed word merely because c is observed. Their joint containment can be tested in an acquired graph module, as below.

## 2. The exact first-crossing inequalities

Assume c>0, cx already lies in the chosen half-open coefficient cube, and put k=c+1. Define the first carry

    w=kx-[kx] in R.

If c>=1, every coefficient of w is 0, 1 or -1. At a wrapped coordinate, w_i has the sign of x_i and

    1/(2k) <= |x_i| <= 1/(2c).                              (3)

For a positive coordinate the lower endpoint is included and the upper endpoint excluded. For a negative coordinate the lower endpoint is excluded and the upper endpoint included. These are precisely the two boundary conventions of [-1/2,1/2); the weak bounds (3) work in both cases. Several coordinates may cross together, including opposite-sign ties. Put v=q0(w), the number of wrapped coefficients.

Since y0=cx and y1=kx-w,

    B0:=q0(y0)=c^2 S,
    B1:=q0(y1)=k^2 S-2k sum_wrapped |x_i|+v.                (4)

The upper bound in (3) gives B1>=k^2S-v/c. The lower bound gives S>=v/(4k^2). Consequently

    B1 >= (1-4/c) k^2 S.                                   (5)

This remains true when v=0. At c>=8 the right side is at least k^2S/2. No sparsity, generic position, unique maximum or independence of rotated readings is used.

## 3. A computable neutral line is forced into every diagonal prefix

The actual graph module for the two tags is

    Gamma_c={(u,z0,z1): u in V,
                         z0-cu in R, z1-ku in R}.           (6)

It is acquired by its rational shear from V direct-sum R direct-sum R. It contains the actual tag in (2), whatever its carries. Its raw neutral submodule

    N_c={(u,cu,ku):u in V}                                 (7)

is an actual saturated unary R-submodule: the quotient map recording the two displayed residuals in (6) has kernel N_c and image R^2.

Give Gamma_c any diagonal metric

    H(u,z0,z1)=omega_x q0(u)+omega_0 q0(z0)+omega_1 q0(z1),
    omega_x,omega_0,omega_1>0.

Its restriction to N_c is q0 on V multiplied by omega_x+omega_0 c^2+omega_1 k^2. Thus the exact squared canonical slope of this unary submodule is

    g_H(N_c)=Q^(-2)(omega_x+omega_0 c^2+omega_1 k^2).        (8)

For c>4, suppose

    S Q^2 >= c/(c-4).                                     (9)

Then S>=Q^-2, B0>=c^2Q^-2 and (5) gives B1>=k^2Q^-2. Therefore

    H(x,y0,y1) >= g_H(N_c).                                (10)

In particular c>=8 and SQ^2>=2 suffice. This conclusion holds for every positive diagonal choice, even one selected after the sample c. It also holds for a cap E larger than the actual tag norm, without assuming that each coordinate cap was separately tight.

Let Z be the complete canonical prefix of Gamma_c through squared slope E, where E>=H(x,y0,y1). Then (10) forces N_c to lie in Z. To see this without a basis-length assumption, project N_c to Gamma_c/Z. Orthogonal projection at every complex place cannot increase its unary squared covolume. If its image were nonzero, its saturation would be a unary submodule of squared scale at most g_H(N_c)<=E, contradicting the strictly larger first slope of the quotient. Thus the entire raw direction is retained, independently of whether the particular tag of x is retained.

For example let ell(u,z0,z1)=ku-z1 in R. If a nonempty actual fiber ell=w is acquired inside Z, adding N_c preserves that fiber and changes its first coordinate by every element of V. Hence its original projected affine lattice has direction V. If its first coordinate lies in V, its projection is all of V. The same statement holds after imposing z0=cu. Norm bounds can still select a proper affine cap, but the underlying membership fiber supplies no smaller original ideal.

This is a theorem about adjacent first crossings and diagonal metrics. It is not a theorem about arbitrary phases, nonadjacent crossings, coupled metrics, or a normalized state on an occupied affine cap.

## 4. The affine improvement survives in the exact original metric

The coefficient midpoint

    a_w=w/(2k)

satisfies, by (3),

    q0(x-a_w)
      =S-(1/k) sum_wrapped |x_i|+v/(4k^2)
      <=S-v/(4k^2).                                       (11)

Thus any nonzero first carry supplies a strict affine distance improvement. Ties only increase v; no sign ambiguity affects (11). The target a_w need not belong to V, and its denominator is explicitly retained.

A root carry also gives an exact original-metric improvement, without losing the gain to the near-isometry error of a frame. Write the original transported unary metric as

    q_alpha(u)=Tr(alpha u bar u)/n,  alpha totally positive.

For w=epsilon zeta^i, epsilon in {1,-1}, define the coefficient functional ell_w(u)=epsilon u_i. Its metric-dual vector is alpha^-1 w, since the original bilinear pairing with that vector is exactly ell_w. Put

    nu=q_alpha(alpha^-1 w)=Tr(alpha^-1)/n,
    a_alpha=alpha^-1 w/(2k nu).

All these quantities and the target are acquired by exact field and rational linear algebra. From ell_w(x)>=1/(2k),

    q_alpha(x-a_alpha)
       =q_alpha(x)-ell_w(x)/(k nu)+1/(4k^2 nu)
       <=q_alpha(x)-1/(4k^2 nu).                           (12)

For a nonzero multi-coordinate carry, the same argument with ell_w(u)=<u,w>_0, nu_w=q_alpha(alpha^-1 w), and target v alpha^-1 w/(2k nu_w), gives a decrement at least v^2/(4k^2 nu_w). This is conditional on acquiring w; it does not price a dense carry bank.

For root carries, all 2n affine fibers and targets are rotations of the fiber and target for w=1. The source and q_alpha are rotation invariant. One charged complete affine reader for that fiber, followed by rotations of its output, suffices if its separately measured cap/determinant gate passes. There is no additional unknown-root lottery. Neither (11) nor (12) proves that this affine reader's gate passes.

## 5. A first crossing itself has a paid probability

Suppose 0<t<=1/18. A certified source cap S<=1/324 suffices; a fixed enlargement of the compact frame enforces this at the small dimensions as well. There is a positive half-integer c=j-1/2 with

    1/(2t)-1 <= c <= 1/(2t)                                (13)

such that cx is unwrapped and (c+1)x has at least one wrap. Here is the endpoint choice. If 1/(2t) is not a half-integer, take the preceding half-integer. If it is a half-integer and some maximum coefficient is positive, take that half-integer minus one; the positive maximum crosses at the included upper boundary of the next cube. If every maximum coefficient is negative, use the half-integer itself; its negative maxima sit at the included lower boundary and cross at the next step. Every other coefficient remains unwrapped at c. Mixed-sign ties are covered by the positive-maximum case.

This c is at least 8, and c<=a/2 because a coefficient of magnitude t lies on the 1/a grid, so t>=1/a. Formula (1), together with |sin z|<=|z|, gives

    p_j >=1/(pi^2 c^2)>=4t^2/pi^2>=4S/(pi^2 n).            (14)

This event supplies a nonzero first carry, not necessarily a root carry. The geometric example with many equal absolute coefficients shows why no root assertion follows from (14).

For any nonzero x in V, ideal containment (x) subset V and AM-GM give S>=Q^-2. Thus a written upper bound Q<=Qmax yields the completely source-independent lower bound

    p_j >=4/(pi^2 n Qmax^2).                               (15)

At the compact-frame scales of Chapter42, Qmax is polynomial in n (for fixed declared enlargement exponents). Sampling (1) to total variation at most 1/(100 n Qmax^2) preserves an inverse-polynomial bound. The published one-coordinate sine sampler has cost polynomial in the written input, log a and the numerical inverse accuracy; it therefore prices this event without enumerating a. Its finite truncation and rational weight approximation have bounded clocks. Constant total-variation accuracy alone would not justify (15).

This is a mathematical event for a fixed protected x. The algorithm observes c, not t, w or the fact that the event occurred. Conditioning on an unrecognized crossing is not an implemented postselection. A complete root-carry fiber reader can process its two-n-element orbit at the price already described, but (14) by itself supplies no probability for that additional root event.

## 6. Exact coupled-metric test and what remains

For an arbitrary written positive invariant Hermitian metric H on Gamma_c, let h_sigma be its local value on the raw vector (1,c,k). Then

    g_H(N_c)=Q^-2 GM_sigma h_sigma.                         (16)

This is input-computable from the restriction of the actual rational Gram to the saturated N_c. Whenever (16)<=E, the same canonical-prefix and affine-direction conclusions follow. Failure of this sufficient test does not prove that the prefix excludes N_c.

The diagonal forcing argument does not extend to all coupled metrics: cross terms can favor an affine translate. After imposing the known unwrapped relation z0=cu and slicing a root carry, the exact residual problem is the original affine lattice V with a shifted positive metric, including its least-lift constant. Its complete reader is available only at its actual radius relative to its actual projected determinant. A one-coordinate distance decrement in (12) is not a dimension drop or a bound that this radius is at most twice that determinant.

For several nonadjacent c_j, the centered residuals can be much smaller than their raw c_j x values; inequality (5) need not hold. Such a construction must charge the actual joint Fourier law, every numerator/denominator, the possible carries, and a full original reader. The present result supplies a precise adjacent-crossing countertest and a retained affine improvement, leaving that different mechanism open.

## Operative dependencies

The actual half-phase law and its bounded classical sine sampler are proved in the [arbitrary-phase proof](ARBITRARY_RATIONAL_PHASES_AND_ONE_OUTPUT_CARRY_GRAPHS.md), Section 5, and explained in [Chapter 42](../../manuscript/advent-2026-working/COMPACT_CANONICAL_FRAMES_AND_JOINT_FOURIER_EQUATIONS.md), Section 9. The canonical-prefix retention principle is developed in [Chapter 31](../../manuscript/advent-2026-working/EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md), [Chapter 41](../../manuscript/advent-2026-working/DETERMINISTIC_FRAMES_AND_SCALAR_FOURIER_EQUATIONS.md), and the [stacked-output companion](STACKED_SCALAR_FOURIER_OUTPUTS_AND_SHARED_WORD_NEUTRALITY.md). Chapter 42 supplies the compact frame and original metric, not an occupied affine center.
