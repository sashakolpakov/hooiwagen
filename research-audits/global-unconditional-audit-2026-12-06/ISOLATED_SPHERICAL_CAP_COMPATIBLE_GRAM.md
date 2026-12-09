# A compatible rational upper Gram on an isolated spherical cap

Research audit, 2026-12-09. Socratic peer derived the cutoff grid, finite-counter latitude moments and rational upper-Gram construction; root independently proposed stereographic coercivity and supplied the separate cap-local point factor. Standard sphere, Wick, Legendre and trigonometric formulas are inherited. All four full private and final repository-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. Mathematical body and citations are frozen after all four final reviews. No mathematical execution is used.

## 1. Domain, exact constraints and edge cases

Retain dyadic degree n>=4 and the actual unary ideal, rational positive invariant energy q=z^T Gz, original grade Delta, cap C0 and conditional coefficient lattice from the [conditional sphere proof](CONDITIONAL_GRADE_SPHERE_GRAM.md). Its acquired branch has the exact capped constraint q=B=Delta t, with 0<B<=C0. Let Q=q+epsilon(c+ell)^2 be an ACTUAL acquired [coarse-score/fine-code encoder](DYADIC_COARSE_FINE_QUADRATIC_ISOLATION.md); throughout the original real cap assume 1<c+ell<U. These encoder hypotheses are needed for the isolated-word statements below. The cap-metric construction itself needs only the supplied rational data and the stated linear-reading cap.

For a rational cutoff C, define the real slice q=B, Q<=C. If C<B the slice is empty. If ell=0, its test is the constant inequality B+epsilon c^2<=C and the slice is empty or the full sphere. Otherwise put

    v=ell G^(-1)ell^T>0, r=sqrt(Bv),
    b=(sqrt((C-B)/epsilon)-c)/r, h=1+b.                 (1)

Here ell denotes its original rational row. Since c+ell>1 on q=B, the slice is exactly the linear cap ell/r<=b. Algebraic comparisons of these fixed-degree quantities handle b<-1 (empty), b=-1 (one real point), and b>=1 (full sphere). At b=-1 the point is z0=-sqrt(B/v)G^(-1)ell^T; decide whether its original coordinates lie in the actual rational lattice and test all original filters exactly. There is no zero-volume normalization. In what follows -1<b<1 and a written rational 0<h0<=min(h,1) is supplied or acquired by algebraic comparison. Its bit height, rather than numerical 1/h0, is charged.

Let nu_C be the normalized Gaussian-induced angular measure on this cap, obtained by whitening q; do not substitute Euclidean surface area on the ellipsoid. Supply F_i(S,Y) in K[S,Y], total degree<=D, and f_i=F_i(Q,W), W=x^3 sigma_(-3)(x), physical degree<=T=4D. First take the exact sphere-identity quotient of their K-span and the IMAGE of the conditional coefficient lattice L_t, retaining original integral lifts. This is the same quotient as for the open cap: a polynomial zero on a nonempty relatively open cap is zero on the whole sphere. Thus the exact positive sphere Gram H0 and quotient coordinates from the sphere proof remain available. No cap-value module is asserted.

## 2. A paid cutoff grid with a thick good slice

For each paid grade B, use cutoffs C_j=B+j epsilon/4, 0<=j<=ceil(4U^2)+3. All false and empty slices are charged. On a successful isolation draw, the first nonzero Q-word x* is an original minimum and its next-word gap is at least epsilon. At its original grade B there is a grid cutoff

    Q(x*)+epsilon/4 <= C_j <= Q(x*)+epsilon/2.           (2)

Hence this slice contains exactly that one nonzero original word. The grid does not identify the good draw, the correct grade or the occupied slice. Other branches may contain more words or none.

Write a*=c+ell(x*) in (1,U). The cap boundary exceeds ell(x*) by at least

    sqrt(a*^2+1/4)-a* >= 1/[4(2U+1)].                  (3)

The last bound also holds for every increment between1/4 and1/2, by rationalizing the difference and using sqrt(a*^2+1/2)<=U+1. Since the original real cap bounds both c+r and c-r between1 and U, r<=U. Therefore either the slice is the full sphere, or its normalized height satisfies h>=1/[4U(2U+1)]. This proves a polynomial numerical thickness on the canonical-unitary acquired chart, independently of the ORIGINAL ideal height. It proves no continuous certificate margin. A supplied h0 may always be decreased to at most1.

The grid has O(U^2) cutoffs per grade. The numerical grade count and U are explicitly paid. They are polynomial in n for the [published canonical-unitary chart](COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION.md); the same statement is not a polynomial-bit guarantee for an arbitrary exponentially large written chart range.

## 3. Stereographic coercivity used only for precision

Put d=n-1. For every polynomial f of physical degree<=T on the sphere and its cap of height h>=h0, the following deliberately loose comparison holds:

    E_sphere |f|^2 <= K0 E_cap |f|^2,
    K0=2^(2d+16T)(2T+1)^2 (2/h0)^(d+4T).              (4)

For h<=1 rotate the cap center to the north pole and stereographically parametrize it by |y|<=rho, rho^2=h/(2-h)<=1. Along each direction omega, P_omega(t)=(1+t^2)^T f(stereo(t omega)) is a polynomial of degree L<=2T. On [rho/2,rho] expand it in the ordinary Legendre orthogonal basis. The elementary bound |P_j(s)|<=max(1,2|s|)^j for the standard Legendre polynomial gives, after the affine interval change s=4t/rho-3,

    |f(stereo(t omega))|^2
      <=(2/rho)(2T+1)^2(256/rho^2)^(2T)
           integral_(rho/2)^rho |f(stereo(s omega))|^2 ds.

Indeed the reproducing sum has weight sum_(j=0)^(2T)(2j+1)=(2T+1)^2; use 2 max(1,|4t/rho-3|)<=8(1+t/rho), (1+t/rho)^2/(1+t^2)<=2/rho^2, and (1+s^2)^(2T)<=2^(2T). The Legendre bound follows directly from P_j(s)=pi^(-1) integral_0^pi (s+sqrt(s^2-1)cos(theta))^j dtheta: inside[-1,1] the integrand base has modulus<=1, and outside it has modulus<=2|s|. The identity itself follows by binomial expansion. This is a proof estimate, not an algorithm expanding a large physical polynomial space.

The normalized stereographic radial density is c_d t^(d-1)/(1+t^2)^d, where c_d=2/Beta(d/2,d/2)>=1 for d>=3. On the annulus it is at least rho^(d-1)2^(-2d+1). Integrating the preceding pointwise bound over directions and then the whole sphere gives at most 2^(2d)(2T+1)^2 2^(16T) rho^(-d-4T) times the UNNORMALIZED cap integral. That integral is at most the normalized cap mean. Finally rho^2>=h/2 and the weaker integer exponent in(4) suffice. For h>1 use the contained hemisphere h=1, whose unnormalized integral is no larger than the original cap integral; the same argument with h0<=1 proves(4).

Thus log K0=O((n+T)log(2/h0)+log(T+1)). This possibly exponential-in-degree quantity is used ONLY to bound numerical precision and positive definiteness. It will not be the pointwise evaluation factor in the certificate test.

## 4. Finite-counter cap moments and their certified approximation

Let u=ell(z). Project each of the four field-valued forms x,tau(x),bar(x),bar(tau(x)) orthogonally to ell in the inverse-q metric. For a form v_a^T z write L_a=alpha_a u+L_a^perp, with alpha_a=(v_a^T G^(-1)ell^T)/v in K. The residual Gaussian BILINEAR covariance, with no conjugation because conjugated forms are separate, is

    Cperp_ab=(1/2)(v_a^T G^(-1)v_b
                  -(v_a^T G^(-1)ell^T)(ell G^(-1)v_b)/v).

Conditioned on u, the residual direction is uniform on the sphere in the (n-1)-dimensional perpendicular space, of residual energy B-u^2/v. A homogeneous residual product of even degree2k therefore has mean (B-u^2/v)^k/((n-1)/2)_k times its Gaussian Wick moment with covariance Cperp; odd residual products vanish. Expand Q=B+epsilon(c+u)^2 and the alpha_a u parts, perform the four-form Wick contractions, and expand the last radial factor. Every Gram entry in a selected quotient basis becomes

    Gcap_sigma,ab=sum_(j=0)^(8D) mu_j sigma(A_j,ab),
    mu_j=r^j [integral_(-1)^b s^j(1-s^2)^((n-3)/2)ds]
                   /[integral_(-1)^b(1-s^2)^((n-3)/2)ds],            (5)

with exactly acquired matrices A_j in K of polynomial written height. Here a,b in the first line are matrix indices, distinct from the scalar endpoint b. The original sphere quotient basis consists of acquired K-linear combinations of the supplied lifts, so this calculation retains the same bounded counters. It costs a fixed polynomial in n, number of supplied columns, numerical D and ORIGINAL written height. It does not expand all physical n-variable monomials. The true cap Gram generally has transcendental entries and is NOT asserted to belong to K.

The scalar moments in(5) have certified rational approximations to any requested L bits in polynomial(n,D,L,ORIGINAL beta,log(1/h0)) bit cost. Here is an explicit reason, without numerical quadrature over the sphere. For even n put s=-cos(theta); the integrand becomes (-cos(theta))^j sin(theta)^(n-2) dtheta between0 and theta0=arccos(-b). Because n-2 is even, it is a finite trigonometric polynomial of degree at most j+n-2, with rational coefficients of O(n+j) bit height. Its integral is a rational multiple of theta0 plus finitely many algebraic sine terms divided by positive integers. Coefficients and endpoint sine terms can be acquired by ordinary recurrences, using polynomially many entries.

For b<=0, theta0=2 arctan(sqrt((1+b)/(1-b))). For b>0 subtract the corresponding small complementary angle from pi. The half-angle identity arctan(t)=2 arctan(t/(1+sqrt(1+t^2))) reduces every t in[0,1] to an argument<=sqrt(2)-1. The alternating arctan series then needs only O(L plus written-height) terms. Rational interval bisection for fixed-degree algebraic square roots, recurrence evaluation and explicit tail bounds give certified intervals; pi is handled by the same arctan identity at t=1. No oracle for equality of transcendental values is used.

There is no hidden inverse-cap-mass loop. For h<=1, on s in[-1+h/2,-1+h], 1-s^2>=h/2, so the denominator integral in(5) is at least (h/2)^((n-1)/2)>=(h0/2)^n. For h>1 use the contained lower hemisphere. Hence division, including cancellation in the finite trigonometric expression, costs only O(n log(2/h0)) additional precision bits. Powers r^j and all rational coefficients have polynomial bit heights; their magnitudes and small denominators add only the explicitly charged polynomial precision.

## 5. One compatible rational upper metric

After the exact sphere quotient, let its rank be u>0 and H0 in K its positive sphere Gram. The true cap Grams satisfy Gcap_sigma >=K0^(-1)sigma(H0) by(4). Acquire a rational l0>0 below the least eigenvalue of sigma(H0) for EVERY embedding. An elementary determinant/height bound suffices: bound all conjugates and denominators of the nonzero determinant, use its nonzero rational norm to bound it below, and divide by a common upper bound for the other u-1 eigenvalues. Its logarithmic size is polynomial in n,u and the exact acquired metric height. No algebraic Cholesky coordinates are needed.

Bound uniformly all conjugates of the coefficient matrices A_j in(5) by elementary field-height estimates. Approximate each real mu_j by a COMMON rational muhat_j sufficiently accurately that every embedding has matrix operator error at most eta l0, where eta=1/(4K0). An entry error at most eta l0/u suffices. Form Hhat=sum_j muhat_j A_j in K, replace it by its Hermitian part if necessary, and set

    Hplus=Hhat+eta H0.
    Gcap_sigma <= sigma(Hplus) <= (3/2)Gcap_sigma
                      for every embedding sigma.                  (6)

Indeed the error is bounded in Loewner order by eta sigma(H0), and sigma(H0)<=K0 Gcap_sigma. Thus Hplus is one exactly written positive compatible K-Hermitian metric. Independent unrelated approximations of different embedding matrices would not justify this conclusion; the common rational scalar moments do. The number of bits requested in the previous section is log K0 plus a fixed polynomial in n,u,D and ORIGINAL data height. The procedure never loops numerical K0, 1/epsilon, the fine-code denominator, or the inverse of an unknown passing margin. It supplies a fixed-factor upper approximation, not an exact transcendental cap Gram or a decision at equality for that Gram.

## 6. A sufficient cap test, costs and limits

Use the [spherical-cap pointwise factor](SPHERICAL_CAP_POINTWISE_FACTOR.md): for T>=1,

    sup_cap |f|^2 <= A0 E_cap |f|^2,
    A0=8(n-1)(4096 T^2/h0)^(n-1).                        (7)

The proof applies Videnskii's trigonometric Markov inequality on short inward arcs and integrates a positive-area cone. Its primary input is Erdelyi, Theorem2.11, printed page7, https://people.tamu.edu/~terdelyi/papers-online/BPICA.pdf. In particular log A0=O(n log((T+1)/h0)), without the linear-in-T loss of(4). Combined with(6), A0 sigma(Hplus) makes every cap evaluation contract.

On the ACTUAL image of L_t modulo sphere identities, compute the first nonzero canonical filtration term using Hplus. Its normalized SQUARED determinant scale delta_first gives the sufficient exact test

    delta_first A0<1.                                   (8)

Every element of that term then vanishes at every original word on q=B with Q<=C, by integral evaluation and the [inherited semistable rank-one quotient argument](../../TRACE_BOUND_EXACT_SVP.md). The metric and all comparisons in(8) are algebraic/rational as in the sphere processor. Equality or failure declines. A nonzero quotient lift F(Q,W) is beyond the known sphere identity and retains its original conditional integral evaluation. Apply the existing readable mixed-content/resultant and isolated-Q machinery only with all its acquired encoder, degree, error and coverage hypotheses; filter every returned word by original membership, q=B and Q<=C. This is not automatic readout for an arbitrary extra reading or a signed mixture of relative norms.

All Gram work is polynomial in the written selected span, numerical D,n,log(1/h0) and ORIGINAL height, with a fixed exponent on that last height. Conditional arithmetic and quotient acquisition have their already stated costs. Generic canonical filtration still costs exp(O(u^4 log^2(2n)+u^8)) times a fixed polynomial in acquired/original height; a full polynomial-rank bank does not become affordable merely because its Gram is compact. All grade, cutoff, support and failed branches are charged. Powered Norm(F) contraction remains a separate, potentially stronger sufficient method; the present per-embedding L2 test is not claimed necessary.

This refines the full-sphere domain without claiming a successful span. On the good cutoff supplied existentially by(2), the target contains a single original minimum word rather than its entire minimum shell, and the reference domain has polynomial thickness. Neither property forces(8), supplies a vanishing polynomial, nor proves that independent coefficient sampling hits one. To obtain a global solver it would suffice to prove a readable success in at least one paid true-minimum-grade branch, with all costs and failure probabilities charged. That adequacy theorem remains absent. An individual verified word is not independently certified as minimum by this processor alone.

Review record: all four full private and final repository-copy reviews through (8), Sections1--6 PASS. Mathematical body and citations are frozen after all four final reviews. Promotion changes only portable links and review metadata; no mathematical execution or uniform capture claim is asserted.
