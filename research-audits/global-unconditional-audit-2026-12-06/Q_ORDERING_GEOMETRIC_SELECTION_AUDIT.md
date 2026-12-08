# Joint value modules, coefficient geometry, and a restricted capture limit

The complete [q-ordering module theorem](Q_ORDERING_JOINT_E_VALUE_MODULES.md) passes independent review. Its exact arithmetic output does not imply a universally successful homogeneous relative-norm polynomial. This note gives the coefficient determinant explicitly and proves a growing isolated-minimum family on which every such polynomial of quasipolynomial degree fails the sharp whole-real-ball test. It also bounds every coefficient-submodule normalized determinant, so the proposed small-slope vanishing trigger cannot start there. Other uses of canonical filtration, Gaussian mixtures after taking norms, affine or nonholomorphic polynomials, and arithmetic conditioning are not excluded.

No mathematical producer, checker, numerical experiment, or historical verification was run for this note. The fixed base ideal used below is supported by an existing exact certificate.

## What the acquired module supplies

For the written local E-polynomial bank F on L, the theorem acquires

    V=span_(O_E){F(x):x in L},
    V#={c in E^h : c.V subset O_E}

after exact polynomial identities are quotiented. The pairing defining V# is bilinear, without conjugation. The lower Newton simplex, its triangular unit evaluation matrix, the precision w_q(K)+1, actual global-word local charts, and the global finite-index reconstruction all check. The common-degree binary specialization checks as well: its K+1 projective points have successive denominator valuations

    nu_j(q)=b+w_q(b),  b=floor(j/(q+1)).

In particular the full homogeneous coefficient module has local index sum_(j=0)^K nu_j(q), and every integer-valued coefficient has denominator valuation at most nu_K(q), after the source ideals are accounted for.

For every subsequently supplied nonidentity c, the exact scalar value ideal is J_c=c.V. Its relative ideal norm gives the complete Gaussian normalization of Norm(f_c), by the already-checked simultaneous-minimum CRT argument. This is an efficient evaluation of the normalization for a supplied ray. It is not an optimization theorem for the projectively invariant objective

    B^(Ke) product_sigma kappa_sigma(f_c) / N_E(J_c).     (1)

Here [E:Q(i)]=e and kappa_sigma is a local squared coefficient norm. The ideal image in the denominator is not a fixed quadratic form in c. Even restricting to V# does not remove ideal classes: J_c can be a proper nonprincipal ideal, so an E-scalar need not make it O_E. A coefficient-SVP operation gives a valid sufficient test when its returned coefficient is small enough, but full arithmetic normalization alone does not prove that it optimizes (1).

## Exact determinant of the full free binary coefficient lattice

Put E=Q(zeta_(4e)), with e a power of two, and F=E+. Normalize the canonical metric so the power basis of O_E has Gram I. Let the input free binary metric be q=av_F h, with local Hermitian matrix H. Set

    Delta=Norm_(F/Q)(det H),
    A_K=product_(j=0)^K binomial(K,j),
    I_K=product_P N(P)^(sum_(j=0)^K nu_j(N(P))).

Use the mean local holomorphic Fock metric on the O_E-integer-valued degree-K homogeneous coefficient lattice Lambda_K. Its real rank is d=2e(K+1). In each complex embedding the coefficient Gram determinant is

    (det H_sigma)^(-K(K+1)/2) / A_K.

Taking all embeddings and the coefficient-lattice index gives the exact real Gram determinant and squared normalized determinant:

    det G_(Lambda_K)=Delta^(-K(K+1)) A_K^(-2e) I_K^(-2),
    nd(Lambda_K)^2=Delta^(-K/(2e))
                       A_K^(-1/(K+1)) I_K^(-1/(e(K+1))). (2)

The supplied formal paper interface [Theorem B(b)](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean) uses Phi_d=(sqrt(d)+7)^2/(2*pi), where d is REAL rank. Its first-vector conclusion and nd_1<=nd therefore give the sufficient test

    Phi_d^2 B^K nd(Lambda_K)^2 < 1.                     (3)

This is a sufficient determinant test, not a necessary condition for success. For the intended quasipolynomial paper algorithm the module rank K+1 must also meet its charged rank regime; merely acquiring a quasipolynomial-size coefficient array does not grant a quasipolynomial coefficient-SVP algorithm at arbitrary such rank.

For later bounds define H_M=sum_(a=1)^M 1/a, with H_0=0, and

    eta_e(K)=2*log(2)/(3e)
              + log(K)/(2e)*H_floor((K-1)/(4e)).         (4)

Every odd prime-ideal norm q in this dyadic field satisfies q=1 mod 4e, and at most 2e prime ideals have any one such norm. There is one dyadic prime of norm 2. Since

    nu_j(q)<=j*q/(q^2-1),

we have

    log I_K/[e*K*(K+1)] <= eta_e(K)/2.                 (5)

For the odd part use q/(q^2-1)<=1/(q-1), write q=1+4ea, and bound log(q)<=log(K). This intentionally overcounts possible prime powers, so needs no prime-distribution hypothesis.

Also log A_K<=K^2/2. One proof uses binomial(K,j)<=exp(K*H(j/K)), where H is binary entropy in natural logarithms, followed by the concave-function trapezoid bound sum_j H(j/K)<=K*integral_0^1 H=K/2. Thus the Kth-root threshold in (3) is at most

    B/Delta^(1/(2e)) < sqrt(exp(1))*exp(eta_e(K)/2)
                                      *Phi_d^(-2/K).   (6)

For K<=exp(C*(log e)^c), with fixed C,c, eta_e(K)=o(1). Increasing K can absorb polynomial approximation overhead, but this total-determinant argument still has a constant normalized energy threshold. It does not furnish a worst-case O(e)-scale Hermite bound. A favorable proper-submodule slope could in principle improve it; the next sections test that possibility on a specific family.

## An isolated-minimum family

Use the fixed unitary fractional ideal I_0=U193 in E_0=Q(zeta_64). Its canonical Gram is integral with determinant one, and its exact canonical minimum is 3. These facts were independently certified in the existing [unary recognition](sparse-factor-unary-theta/README.md) and [orthogonal-sum readout](orthogonal-sum-readout/README.md); no class-order assertion or new computation is used here.

For every dyadic e>=16 extend it to I=I_0 O_E in E=Q(zeta_(4e)). Write d=[E:E_0]. Then

    I=direct_sum_(r=0)^(d-1) zeta^r I_0,
    q_can,E(sum_r zeta^r a_r)=sum_r q_can,E0(a_r).

The equality follows from relative-trace orthogonality of 1,zeta,...,zeta^(d-1). Thus I remains unitary, N_E(I)=1, its canonical Gram is integral, and its minimum remains 3. This is an explicit tower family of bounded-height blocks, not an unproved supply of high-dimensional ideals.

On L=I direct_sum I take the constant Hermitian matrix

    H=[[4,1],[1,5]],
    q(x,y)=4q_can(x)+5q_can(y)+2 av Re(x conjugate(y)).

The original Gram is integral. Since

    q(x,y)=3(q_can(x)+q_can(y))+q_can(x+y)+q_can(y),

both nonzero coordinates give q>=18. The first axis attains 12 and the second has minimum 15. Therefore

    mu(L,q)=12,
    every minimum lies in the single E-line y=0.        (7)

The line is already isolated; no multiplicity of candidate lines is responsible for the following failure. The family itself is easy by this displayed decomposition, so it supplies no computational-hardness assertion.

## Failure of every normalized homogeneous norm ray

Let f(X,Y)=sum_(j=0)^K a_j X^j Y^(K-j) be ANY nonzero homogeneous E-polynomial of degree K>=1. Its coefficient-content ideal on I^2 and its full value ideal are

    C_f=sum_j a_j I^K,
    J_f=C_f product_P P^(delta_P(f)).

Put E_f=N_E(J_f/C_f), a positive integer. The [binary polynomial theorem](BINARY_HOMOGENEOUS_POLYNOMIAL_VALUE_DIVISORS.md) gives

    delta_P(f)<=nu_K(N(P)),
    log(E_f)/(Ke)<=eta_e(K).                            (8)

The second inequality is the same small-norm counting argument as (5), now without its factor 1/2. It does not depend on coefficient height, degree distribution, or whether f factors.

Fix one nonzero coefficient a_j. The inclusion (a_j)I^K subset C_f, together with N_E(I)=1, gives N_E(a_j)>=N_E(C_f). At each complex embedding the torus

    |x_sigma|=|y_sigma|=sqrt(B/11)

lies in the local h_sigma-ball of energy B, because 4+5+2=11. Fourier orthogonality on its two phase variables gives

    max_torus |f_sigma|^2 >= |sigma(a_j)|^2 (B/11)^K.

The embedding blocks are independent real coordinates. Choose their phases independently; their combined physical energy is at most B. If gamma_f generates the Gaussian relative norm ideal of J_f, then |gamma_f|^2=N_E(J_f), so

    max_(q(z)<=B) |Norm_(E/Q(i))(f(z))/gamma_f|^2
        >= (B/11)^(Ke) / E_f
        >= exp(Ke*(log(B/11)-eta_e(K))).                 (9)

At B=12 the right side exceeds one whenever eta_e(K)<log(12/11). This holds uniformly for all K<=exp(C*(log e)^c) once e is sufficiently large, for any fixed C,c. Already for e>=16 and K<=4e the odd contribution is absent and eta_e(K)<=log(2)/24<1/24<log(12/11).

Consequently complete joint E-value acquisition, arbitrary E-linear coefficient selection, full ray normalization, and arbitrary newly acquired homogeneous tensor powers of quasipolynomial total degree cannot make this strict WHOLE-REAL-BALL norm test succeed on every isolated-minimum input. The argument covers all homogeneous f, so it survives invertible E-linear coordinate changes and polynomial sums made before taking the norm. It is stronger than an LLL decline or failure of one Fock reference: no valid upper bound for that whole-ball supremum can be strictly below one.

This does not address Gaussian sums of already-taken norms, conjugated source variables, affine translations, nonholomorphic polynomials, or certificates restricted by additional acquired arithmetic/energy equations. Those operations can change the function or the real domain on which a bound is required.

## A lower bound for every E-stable coefficient-submodule slope

The following bound concerns the same full integer-valued homogeneous coefficient lattice, not merely individual polynomial values. Set

    D_K=product_P P^(nu_K(N(P))),
    J=I^(-K) D_K^(-1),
    Lambda_K=Int_hom^K(I^2,O_E).

The projective Newton coefficient-denominator bound gives the local and hence global inclusion

    Lambda_K subset J^(K+1).                            (10)

Also log N_E(D_K)/(Ke)<=eta_e(K).

For any E-rank-r module S contained in J^P, with the canonical coefficient metric, one has

    covol_can(S)>=N_E(J)^r.                             (11)

Indeed choose a pseudo-basis S=sum_(i=1)^r A_i u_i. Let A=product_i A_i and choose a nonzero r-by-r coordinate minor delta of the row matrix U. Containment in J^P gives the ideal inclusion A*delta subset J^r. At every embedding, Cauchy--Binet gives det(U_sigma conjugate(U_sigma)^T)>=|sigma(delta)|^2. The canonical volume formula therefore implies

    covol_can(S)=N_E(A) product_sigma det(U_sigma conjugate(U_sigma)^T)
                >=N_E(A*delta)>=N_E(J)^r.

Thus nd_can(S)^2>=N_E(J)^(1/e)=N_E(D_K)^(-1/e), using the definition nd=covol^(1/(2er)). This argument is for E-stable modules; it makes no assertion for arbitrary real subspaces.

For the chosen H, lambda_max(H)=(9+sqrt(5))/2. The degree-K local Fock coefficient Gram dominates lambda_max(H)^(-K) times the canonical Fock Gram. The latter has diagonal entries 1/binomial(K,j)>=2^(-K). Consequently every E-stable coefficient submodule satisfies

    nd_Fock(S)^2 >=(9+sqrt(5))^(-K) N_E(D_K)^(-1/e),
    12^K nd_Fock(S)^2
       >=exp(K*(log(12/(9+sqrt(5)))-eta_e(K))).           (12)

For every quasipolynomial degree bound this is greater than one for sufficiently large e. It is already greater than one for e>=16 and K<=4e: eta_e(K)<1/24, whereas 9+sqrt(5)<45/4 and log(16/15)>1/16.

The canonical-filtration invariance theorem in the supplied paper interface makes its terms E-stable for this marked cyclotomic coefficient lattice. Hence its minimum normalized determinant cannot satisfy the proposed sufficient trigger nd<B^(-K/2) at B=12. This conclusion permits other uses of the filtration, including structural readout that does not demand a below-threshold polynomial norm or slope. It also permits conditioning on already acquired equations, which changes the coefficient metric/domain and is not covered by (12).

## Consequence for the next constructive step

The joint value module is a complete, useful arithmetic operation. The new obstruction shows why an unconditional proof cannot finish merely by applying coefficient-SVP or a small-slope test to the full homogeneous local-polynomial norm family and then increasing its degree quasipolynomially. A uniform argument must use an operation outside that restriction, or prove that another already-priced structural branch handles all inputs where it occurs. This note establishes neither a lower bound for unrestricted tensors nor a barrier to the global SVP goal.

The socratic peer independently checked the whole-ball coefficient argument, odd-prime norm estimate, isolated-minimum construction, projective denominator inclusion, and Pluecker-coordinate volume bound. The q-ordering module theorem and its geometric consequences were reviewed as separate statements. No new experiment was needed.

A subsequent [four-block construction](FOUR_BLOCK_ESCAPE_OF_HOMOGENEOUS_RAY_LIMIT.md) gives a strict constant-degree certificate on this SAME family. It restricts to an index-four subfield, uses F-linear Galois-coordinate maps, polarizes fifteen partial-norm columns, and contracts a fifth same-variable power. These are outside the homogeneous E-polynomial ray family analyzed here. The [independent combined audit](NONHOLOMORPHIC_AND_GALOIS_BLOCK_VALUE_AUDIT.md) verifies the metric scaling, full ideal normalization and four saturated children. This positive escape does not supply a uniform chart or margin on arbitrary inputs.
