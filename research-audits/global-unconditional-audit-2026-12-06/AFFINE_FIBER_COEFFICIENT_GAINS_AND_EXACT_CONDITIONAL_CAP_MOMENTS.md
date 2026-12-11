# Affine-fiber coefficient gains and exact conditional cap moments

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

A written integral reading can be used twice: to restrict the original words to an actual affine fiber, and to enlarge the polynomial coefficient module using integrality only on that entire affine source. The second operation is different from merely intersecting a reference body with a hyperplane while retaining the old global module. This note acquires the new module exactly, measures its determinant gain, and computes compatible volume Grams on full affine ellipsoids without a volume sampler. It gives a strictly stronger measured test on the same ellipse metric in an explicit example. It does not supply a passing first-bearing fiber on arbitrary high-minimum inputs.

The useful arithmetic restriction is an infinite, input-acquired affine lattice. No module integral only on a finite cap or an unknown first shell is assumed. All word inverses and objectives below are the actual original ones.

## 1. An attained reading and its entire affine source

Let K=Q(zeta_(2n)), n>=2 dyadic, R=Z[zeta], and let I be an actual fractional R-ideal. Its ordinary rational coordinates carry the original positive rational invariant form q(x)=x^t Gx. Supply k independent integer readings on I, written as an ordinary rational matrix A, and an integer label b. Integer HNF either rejects an unattained label or returns

    I_b={x in I: Ax=b}=p_b+K_b,
    p_b in I,  K_b=I intersect ker A,  rank_Z K_b=d=n-k.   (1)

The label is attained precisely when this system has an integral source-coordinate solution. No short point in the fiber is asserted. The actual kernel basis and p_b have polynomial written height. If d=0, test the unique word directly. Assume d>=1 below.

For T>=1 define the coefficient module

    Lambda_b,T={P in K[X], deg P<=T: P(p_b+K_b) subset R}. (2)

It is stable under multiplication of all coefficients by R, although K_b need not be R-stable. Its native rank is T+1. Indeed, sufficiently large powers of an integer clearing p_b and a kernel basis give a full integral submodule. Evaluation at p_b,p_b+v,...,p_b+Tv for a nonzero kernel basis vector v is an invertible Vandermonde matrix, bounding (2) inside a full discrete lattice.

Write the actual kernel basis as v_1,...,v_d. Newton differences give the exact equivalence

    P(I_b) subset R
       iff P(p_b+sum_i alpha_i v_i) in R
            for all alpha_i>=0, sum_i alpha_i<=T.        (3)

The forward differences are integral combinations of these values, and the integer binomial polynomials remain integral at negative arguments. Thus the finite simplex controls the ENTIRE affine source, not just its nonnegative cone. There are binom(d+T,T) evaluations. An invertible column-rank minor, common denominator clearing and integer HNF acquire the complete module, its R-action and polynomial lifts. The translation p_b is retained throughout.

Let Lambda_I,T be the full degree-at-most-T module integral on I. Since I_b is a subset of I,

    Lambda_I,T subset Lambda_b,T,
    J_b,T=[Lambda_b,T:Lambda_I,T] is finite.              (4)

Both sides are actually acquired; HNF computes J_b,T exactly. For ANY one compatible positive Hermitian coefficient form H, in the same monomial coordinates,

    g(Lambda_b,T,H)
       =g(Lambda_I,T,H) J_b,T^(-2/[n(T+1)]).              (5)

Here g is the squared normalized ordinary determinant. This is an exact index gain, not a bound on an unknown evaluation module.

If H has a certified point factor A_H on a reference body C inside the affine plane Ax=b, the measured test

    A_H g(Lambda_b,T,H)<1                                (6)

forces a nonzero strict canonical prefix below 1/A_H. Evaluation at each actual x in I_b intersect C is an R-linear map on the coefficients into R. The same successive semistable quotient argument as in the reviewed cap proofs makes the whole prefix vanish there. Factor one nonzero polynomial over K and test every field root against I, Ax=b, the original body and objective. This recovers every NONZERO original word satisfying the final filters, with the standard separately paid filtration confidence. Zero still counts toward the degree bound on the number of protected words.

Thus (5) strengthens the test on a FIXED metric and FIXED reference body whenever J_b,T>1. It does not say that an arbitrary fiber passes.

## 2. The degree-one gain has an exact ideal description

Form the actual R-ideal J=R K_b inside I, using the scalar rotations of a kernel basis. This use of ideal span describes the coefficient conductor; it does NOT replace the affine source I_b in membership tests. In the basis 1,X-p_b, (2) at T=1 is exactly

    Lambda_b,1=R direct_sum J^(-1)(X-p_b).               (7)

A linear polynomial c+a(X-p_b) is integral on the fiber if and only if c is integral and aK_b subset R, equivalently aJ subset R. On the whole ideal I, the same translated basis gives R direct_sum I^(-1)(X-p_b), since p_b belongs to I. Therefore

    J_b,1=[I:J].                                        (8)

This identity retains the offset without asking that p_b be a shortest word or the least-energy real point. It also makes precise when the first affine coefficient space gains nothing: if R K_b=I, its degree-one module is unchanged. Higher-degree J_b,T remains the acquired index (4), not an inferred power of (8).

## 3. Exact conditional geometry and moments

Take a written energy U and use the full affine ellipsoid

    C_b(U)={x in the real coefficient space: Ax=b, q(x)<=U}.                    (9)

This is a reference body for (1), with Euclidean volume in its d-dimensional affine span. It is not the volume measure of its intersection with an extra carry box. Extra chamber filters can still be applied to the final roots, provided the desired word lies in (9).

Put S=A G^(-1) A^t. The exact real minimizer, residual energy and covariance operator are

    p=G^(-1) A^t S^(-1)b,
    E=b^t S^(-1)b=q(p),  Delta=U-E,
    C=G^(-1)-G^(-1)A^t S^(-1)A G^(-1).                 (10)

All are rational matrices or vectors. The point p need not belong to I_b. If Delta<0 the body is empty; if Delta=0 test p directly and discard zero for SVP. For Delta>0, q(p+z)=E+q(z) on ker A, and C is the inverse metric on that subspace in ambient coordinates.

Uniform d-ball moments give a complete exact formula. For real or complex linear functionals l_1,...,l_(2j),

    E_C product_(a=1)^(2j) l_a(x-p)
       = Delta^j / product_(h=1)^j(d+2h)
          * sum_pairings product_{pairs {a,b}} l_a C l_b^t. (11)

Odd moments vanish. The bilinear expression in (11) is not a Hermitian pairing; conjugated functionals are inserted explicitly when required. To prove (11), write a standard real Gaussian as its independent radial part times a uniform direction. Gaussian completion of squares gives the pairing sum; dividing by its radial moment and multiplying by the d-ball radial moment d/(d+2j) gives the displayed denominator. Equivalently the Gaussian generating function exp(t^t C t/2) yields the pairing sum directly. This is an analytical identity, not a Gaussian sampling step.

At every embedding, apply (11) to the powers of sigma(x-p) and its conjugate. Because p, C and the physical coordinate coefficients are rational or in K, the results are embeddings of ONE exactly written K-Hermitian matrix H_b,T in the polynomial basis 1,X-p,...,(X-p)^T. It is positive: a nonzero univariate polynomial cannot vanish identically on the nonconstant image of a positive-dimensional rational affine subspace. The true affine-volume Gram is therefore acquired exactly, with no sampling failure and no algebraic compositum of all embeddings.

Two low-degree formulas clarify the normalization. At a chosen complex place let l be the row representing sigma(x-p), and put nu=l C bar(l)^t, kappa=l C l^t. Then

    E |sigma(x-p)|^2 = Delta nu/(d+2),
    E sigma(x-p)^2 = Delta kappa/(d+2),
    E |sigma(x-p)|^4
       = Delta^2(2 nu^2+|kappa|^2)/[(d+2)(d+4)].         (12)

Consequently, in the centered scalar variable X=sigma(x-p), the monic degree-two polynomial
X^2-Delta kappa/(d+2) has squared norm

    2 Delta^2/[(d+2)(d+4)]
        * [nu^2-|kappa|^2/(d+2)].                       (13)

The degree-one column and this column are orthogonal by the vanishing of odd moments. These formulas are volume moments, not squared radii of the complex projection.

## 4. A priced sharper point factor for the exact moment Gram

A universal safe point factor for (11) is binom(d+T,T)^2. A sharper one can be acquired exactly for this particular full affine ellipsoid. The complex projection at sigma is a filled ellipse, possibly a segment, with squared semiaxes the eigenvalues of

    Delta B_sigma C B_sigma^t,                          (14)

where B_sigma has rows Re l and Im l. For the exact local Gram H_sigma, the squared evaluation norm is

    K_sigma(z)=v(z)^t H_sigma^(-1) bar(v(z)),
    v(z)=(1,z,...,z^T)^t.                               (15)

Translation of the scalar variable to p is understood consistently. A certified rational A_H strictly above every maximum of (15) on (14) is a valid point factor in (6).

This maximum has a finite polynomial-cost calculation in n, numerical T and the written coefficient height once H is acquired. In a nondegenerate ellipse, (15) is a sum of squared absolute values of holomorphic polynomials, hence subharmonic. Its maximum occurs on the boundary. Parametrize that boundary by an affine real map of
((1-t^2)/(1+t^2),2t/(1+t^2)), including t=infinity. The derivative of the resulting rational function has degree O(T). Isolate all its real roots and evaluate them and the point at infinity. In the segment case use the endpoints and the real critical roots of the degree-at-most-2T polynomial restricted to the segment. A constant case is immediate.

Every calculation uses one embedding at a time. The two-dimensional eigendata, or a triangular square-root parameterization of (14), adds only a fixed number of algebraic square roots to that one degree-n field; its algebraic degree remains polynomial. Standard exact univariate algebraic root isolation and comparison therefore price all candidates without assembling a common extension for all sites. Strict rational slack can be chosen after an exact algebraic comparison with the threshold g(Lambda_b,T,H)^(-1); equality is a failed strict trial. Algebraic separation bounds keep the required bits polynomial in the acquired algebraic degree and height. Thus no indefinitely refined numerical test is hidden here.

The resulting criterion uses the actual conditional moment matrix and its actual reproducing kernel. It is not asserted to dominate the Chebyshev metric for every ellipse. Both metrics can be tested on the same enlarged module (2). For the Chebyshev choice, the original sufficient determinant is simply multiplied by the explicit index factor in (5).

## 5. A strict, fully exact gain on the same ellipse metric

The following small example demonstrates that the affine-source gain is real; it is not a new difficult lattice family. Take I=Z[i] in its coefficient metric, impose Im x=1, and set U=7/4. The reference fiber is

    C={i+t: t real, |t|<=sqrt(3)/2};
    I_b=i+Z,  I_b intersect C={i}.                      (16)

Its degree-two coefficient module, in W=X-i, has R-basis
1,W,W(W-1)/2. Its index over the raw monomials is |N_(Q(i)/Q)(2)|=4. On all of Z[i], the corresponding raw-to-integer-valued index is only2, from the unique norm-two prime and w_2(2)=1. Both claims also follow by the explicit Newton evaluations at0,1,2 and at Gaussian residue representatives.

Use the reviewed Chebyshev ellipse with center i, rho=6/5, and field scale b=3/7. Its semimajor axis is61/70, whose square3721/4900 exceeds3/4, so it encloses (16). The same compatible degree-two metric has complex determinant

    det H=(3/7)^6(61/30)^2(1921/900)^2
         =13,731,386,761 /117,649,000,000.               (17)

With n=2 and u=3, the forced-prefix criterion is exactly27 det H<J, where J is the raw coefficient index. Integer comparisons give

    2 <27 det H<4.                                      (18)

Indeed the middle numerator over the denominator in(17) is370,747,442,547, between235,298,000,000 and470,596,000,000. Thus the old whole-I coefficient module fails this SAME metric test, whereas the actual affine-source module passes. The returned polynomial lists the actual nonzero fiber word i. All data and the attained label are explicit, and the calculation uses neither a sampled moment nor a hidden lattice word. No claim about high normalized minima is inferred from this Gaussian example.

## 6. Reading banks and the high-minimum scale

A finite reading bank can be paid without choosing an occupied label. If ell_j(x)=<v_j,x>_q is integral on I and q(x)<=U, then |ell_j(x)|<=sqrt(U q(v_j)). Enumerate these integer intervals, rejecting unattained joint labels by HNF. If k=O(log n), U and the q(v_j) are polynomial numerical, the complete label bank has n^(O(k)) strict quasipolynomial size. Every first below U belongs to one actual branch. All its module, metric and false-root costs remain charged. At a canonical integral unimodular source, U=n is a valid original upper cap; it is not a supplied exact minimum grade.

For orientation, the natural full-fiber ellipse can be calculated sharply on a canonical unary form q_alpha(x)=Tr(alpha x bar(x))/n. Its original squared determinant scale is g(I) GM(alpha); call this g_L. Under one real reading the physically whitened orthogonal projection has local two-dimensional blocks with eigenvalues1 and1-ell_sigma, where0<=ell_sigma<=1 and sum over complex places ell_sigma=1. The projected ellipse's semiaxes are

    sqrt(n Delta/[2 alpha_sigma]) times
                        1 and sqrt(1-ell_sigma).        (19)

The square of its capacity, namely one quarter of the squared sum of its semiaxes, contributes

    D_fiber=[n Delta/(2g_L)] GM f_sigma,
    f_sigma=((1+sqrt(1-ell_sigma))/2)^2.                 (20)

Here GM includes both conjugate embeddings. The elementary concavity bound log f_sigma>=-ell_sigma log4 gives

    D_fiber >=[n Delta/(2g_L)]4^(-2/n).                 (21)

An off-center enclosing ellipse cannot decrease this lower bound: averaging its containment inequalities at opposite points recenters it safely, and centered ellipse containment is positive-semidefinite ordering of the two shape matrices. The sum of their square-root eigenvalues is monotone.

Thus at g_L=1 and mu of order n, a ONE-reading full-fiber ellipse needs nearly all original energy to be explained by q(p) before its geometric D becomes small. This statement is only about that un-clipped reference shape. Equations(4)--(6) expose an independent arithmetic gain, and a clipped carry chamber can have different projections. Neither effect is discarded by(21).

The conditional volume metric is also different. Before any reading, a circular projection has radius squared nU/(2 alpha_sigma), while its degree-j volume moment is

    E |sigma(x)|^(2j)
      =j! (U/alpha_sigma)^j product_(h=1)^j n/(n+2h).   (22)

Large support radii therefore cannot be substituted for these moments, nor can small moments be used with the Chebyshev point factor without proof. Formula(15) supplies the correct measured factor for the exact moment choice.

A mere affine change of scalar coordinates supplies no additional gain by itself. If X is replaced by aX+c, a in K nonzero, and the source, body, coefficient module and metric are all transported, polynomial composition is an R-linear isometry of the actual coefficient lattices. Their determinant, evaluation norms and canonical tests are unchanged. For the unary ideal formula, GM|a|^2 cancels between the squared ellipse size and g(aI). A new gain must come from an actual source restriction, a changed reference body, or a different acquired polynomial family, rather than coordinate notation alone.

## 7. Costs, guarantees and sources

For a fixed numerical degree T the shifted simplex, exact HNF index, Wick moments, point-factor maximization and complete root filtering cost

    (n+d+T+1)^(O(T+1)) poly(original and reading bits).   (23)

This deliberately retains the finite simplex/pairing sizes. The q-ordering improvement for an ideal is not assumed for the additive affine kernel. The full coefficient module has native rank T+1 over K, and its canonical call retains

    exp(O((T+1)^4 log^2(2n)+(T+1)^8))
                            poly(acquired height, confidence bits). (24)

The bank multiplies these costs. Every strict false test, unattained label, empty body, zero singleton and extraneous root is included. Conditional correctness requires a passing first-bearing branch and the declared preparation/filtration confidence; no new passing-rate bound is asserted.

The operative proofs are the [Chebyshev ellipse criterion](CHEBYSHEV_ELLIPSE_METRICS_ON_SOURCE_ACQUIRED_CAPS.md) (reviewed source SHA256 2be0495055c44f6a8dcba60a3fdca8ba05bd9d5110f42fd1885f373bdfb905d7), its [exact monotone-energy addendum](MONOTONE_ENERGY_SEARCH_FOR_CERTIFIED_ELLIPSE_CAPS.md) (reviewed source SHA256 5259c46a21e4ba7958c30df0a8ae1a2d05b462eb5fe94bdbfbca4caa72a27e6e), and the [scalar-packed extension](SCALAR_PACKED_ELLIPSE_GATES_AND_MONOTONE_ORIGINAL_CAP_READOUT.md) (reviewed source SHA256 a1e8dd105d9c35aae92bd2ee689075c92132de4f151a6628b27a7a158a4accb8). The output-integral affine-module argument specializes the [actual additive-source construction](SCALAR_PACKING_ORIGINAL_CAP_GRAMS_AND_FIXED_RANK_WORD_READOUT.md), reviewed source SHA256 12bb0f687d798fde6dc7fbdfe5d1594aa282ce8a1325dcfd4fbca575bbc0a0be; the [fixed-rank isolation proof](SINGLETON_CARRY_CHAMBERS_AT_EVERY_FIXED_NATIVE_RANK.md), reviewed source SHA256 e4987617d29028282dda17003838e7e79299aaf5aeb7fbcd40128f3e5fb1ebfa, supplies a paid chamber bank only, not any passing premise here. These hashes identify the reviewed source drafts; the linked publication copies have documented editorial transformations. The covariance calculation is ordinary Gaussian/ball moment algebra; the exact determinant gain is ordinary lattice index arithmetic. No novelty claim is made for either constituent identity.
