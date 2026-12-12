# Full cyclotomic averaging: exact primitive residue and lost integral lift

Analytical audit, 8 December 2026. The author, root, proof auditor and
results auditor completed full saved reviews of the working proof and
final repository copy through (10), Sections 1--5: all PASS. The
mathematical body is frozen. This is separate from the published
Gaussian/cross-parity batch. No
mathematical program, experiment, verifier, build, import or replay was
run, and no frozen source or publication checkout is edited.

Full root-of-unity averaging has an exactly acquired image of dimension
r^2 n/2 and retains the original primitive residue on every projective
input. It preserves PSD and trace, but the existing degree-32 unitary
ideal has a unique false trace-one quotient minimum in its genuine
positive primitive query at B=3. The image, parity and normalization
below locate precisely why the stronger Gaussian capture does not
survive further averaging. No new integer-point supplier is claimed.

## 1. The exact full average and its dimension

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=O_K, pi=1-zeta, and let
L=Z^D be a positive integral projective R-lattice of rank r, D=rn.
Retain the original Gram G, q(x)=x^tGx, marking J with J^n=-Id,
and original residue map L -> L/pi L=F_2^r. Define on ordinary
symmetric tensors

    A(F)=(1/n) sum_(j=0)^(n-1) J^j F (J^t)^j,
    Lambda_A=A(Sym_D(Z)).                                  (1)

Conjugation by J has order n on symmetric tensors. Thus A is a
rational projector onto the invariant symmetric subspace. It preserves
PSD and original trace:

    Tr(GA(F))=Tr(GF),
    Tr(GA(xx^t))=q(x).                                    (2)

All entries of Lambda_A have denominator dividing n in the original
ordinary basis. This is the EXACT image lattice; no integral overmodule
is substituted.

For an invariant symmetric Z, the operator ZG commutes with J and is
selfadjoint for G. The commuting rational endomorphism algebra is
End_K(KL)=M_r(K). Its selfadjoint subspace has rational dimension

    dim_Q im(A)=r^2 [K^+:Q]=r^2 n/2.                       (3)

Indeed, in a K-basis, multiplying a selfadjoint operator by the
Hermitian metric identifies this subspace with Hermitian r-by-r
matrices over K. Their r diagonal entries lie in K^+, and their
r(r-1)/2 upper entries lie in K. This dimension is smaller than the
Gaussian image dimension (rn/2)^2 once n>2.

The full average already contains the Gaussian average: if
I=J^(n/2) and Q(F)=(F+IFI^t)/2, then A(Q(F))=A(F).
The additional averaging need not preserve the integral Gaussian image.
Its denominator and its field-rank normalization must be retained.

## 2. Primitive residue descends on arbitrary projective L

For an ordinary integral symmetric F, write

    delta_0(F)=A_res diag(F) in L/pi L,

where A_res is the original quotient map in an ordinary basis.
We claim that ker(A) intersect Sym_D(Z) is contained in ker(delta_0).
Consequently there is a well-defined exact map

    delta:Lambda_A -> L/pi L,
    delta(A(F))=delta_0(F),  delta(A(xx^t))=[x].             (4)

This assertion does NOT require a global free R-basis of L.

To prove it, fix an arbitrary F_2-linear functional
lambda:L/pi L -> F_2. It is R-linear for the quotient action.
Projectivity of L makes Hom_R(L,-) exact, so the reduction
R -> R/pi R lifts lambda to an R-linear map ell:L -> R.
Write E_ell for its integer matrix from the original ordinary basis
to the coefficient power basis of R, and put

    B_ell=E_ell^t E_ell.

The quadratic form x -> q_0(ell(x)) is integral and J-invariant,
because coefficient length is preserved by multiplication by zeta.
For y=sum_(j=0)^(n-1) y_j zeta^j in R,

    q_0(y)=sum_j y_j^2=sum_j y_j=y mod pi  (mod 2).

Thus q_0(ell(x)) reduces modulo two to lambda([x]). For every
ordinary symmetric integral F, polarization modulo two gives

    Tr(B_ell F) mod 2=lambda(delta_0(F)).
    Tr(B_ell A(F))=Tr(B_ell F).                            (5)

The second equality uses J-invariance. If A(F)=0, (5) vanishes for
every lambda, forcing delta_0(F)=0. This proves (4).
The invariant trace functionals (5) also give integral witnesses for
the descended residue, not merely a dimension-count argument.

The map delta is surjective: every original residue has a word x, and
A(xx^t) has that residue. Its zero-residue image sublattice therefore
has index 2^r in Lambda_A. The basis-independent identity
diag(UFU^t)=U diag(F) modulo two gives the same conclusion in any
ordinary integral chart.

## 3. Operational acquisition and costs

Apply the INTEGER map nA to the standard ordinary symmetric-matrix
generators. Integer HNF acquires its exact image and recorded integer
preimages. Divide the output generators by n and transport their
original diagonal residues. Equation (4) proves consistency with every
relation. Image membership and the requested affine residue can then
be tested by ordinary exact linear algebra, without acquiring the
individual maps ell or any growing-field principal ideal generator.

If explicit witnesses B_ell are desired, solve the integer equations
E_ell J=J_coeff E_ell together with the modulo-two column-sum
conditions. The projective lifting proof establishes solvability, and
integer linear algebra gives polynomial-height solutions. This is
optional for the image algorithm.

All displayed matrices, image bases and affine tests have polynomial
written-bit cost. For a PSD proposal Z with Tr(GZ)<=B,

    0<=Z<=B G^(-1),
    |Z_ab|<=B sqrt((G^(-1))_aa (G^(-1))_bb).               (6)

Together with denominator n, this bounds all candidate bits polynomially
in the original input and log B. The image has the dimension in (3),
but exact image membership, residue and PSD still do not imply an
original word factor. The next section gives a positive primitive
instance where even exact trace minimization loses that factor.

## 4. A normalized scalar formula and an existing positive control

In ring rank one write L=U subset K with coefficient metric
q_0(x)=av_K(x bar(x)), where av_K=Tr_(K/Q)/n.
Let B_U be its rational coefficient basis, so G=B_U^t B_U.
For h in K^+ write M_h for multiplication by h in the orthonormal
coefficient power basis. A scalar covariance h corresponds under the
full average to the ORIGINAL ordinary tensor

    Z_h=(1/n) B_U^(-1) M_h B_U^(-t),
    Tr(GZ_h)=av_K(h).                                    (7)

In particular a word x has A(xx^t)=Z_(x bar(x)), where the xx^t on
the left uses its original coordinates. To see the normalization,
in coefficient coordinates the orbit of 1 is the orthonormal power
basis, so its average is Id/n. Multiplication by x commutes with the
marking and has transpose multiplication by bar(x); transport by B_U
then proves (7). The scalar h=1 therefore gives

    Z_1=G^(-1)/n,                                        (8)

NOT G^(-1). This is exactly where full-field restriction and division
by relative degree can destroy Gaussian or quartic tensor integrality.

Use the already recorded unitary ideal

    n=32, R=Z[zeta_64],
    P=(193,zeta_64-94), bar(P)=(193,zeta_64-154),
    U=P/bar(P),  U bar(U)=R.

[WITTPIC_ALLOCATION.md, the unconditional order-17 example](../../WITTPIC_ALLOCATION.md)
establishes mu(U)=3, mu(pi U)=4 and the nonzero primitive character
of every norm-three vector. These are existing source facts, not new
computations or replays. In particular B=3 and the unique nonzero
class in U/pi U form a genuine positive primitive query.

The tensor Z_1 belongs to the EXACT image Lambda_A, not only the
full Hermitian overmodule. This follows from local original squares.
Write U=P/bar(P). At every rational prime p, choose a generator b_p
of P over R tensor Z_p and put z_p=b_p/bar(b_p). Then z_p generates
U locally and z_p bar(z_p)=1. Its original coordinates lie in Z_p^n,
and its ordinary square lies in Sym_n(Z_p). Formula (7) gives its
average equal to Z_1. Thus Z_1 belongs to Lambda_A tensor Z_p for
every p. Membership in a rational lattice is local at every prime,
so Z_1 belongs to Lambda_A itself.

At p=2, U tensor Z_2=R tensor Z_2 because U has no dyadic valuation.
One can choose z_2=1. Its reduction is the nonzero class, so the
descended residue (4), evaluated locally at two, gives

    Z_1>=0,  Tr(GZ_1)=1,  delta(Z_1)=1,
    mu(U)=3,  mu(pi U)=4>B=3.                             (9)

Hence the exact full-average affine PSD slice contains a false trace-one
point even on a genuine positive primitive instance. No original word
of trace one exists. This is stronger than an unpromised or empty-slice
comparison, but it uses the SAME existing unitary-ideal obstruction.

There is a unique exact nonzero PSD trace minimum in this quotient.
For a general original integral symmetric preimage, its scalar h is an
integer combination of u_i bar(u_i) and
u_i bar(u_j)+u_j bar(u_i). Since U bar(U)=R, every such h is in
R^+=R intersect K^+.
If Z_h is nonzero PSD, every conjugate of h is strictly positive.
Its real-field norm is a positive integer, so AM--GM gives av_K(h)>=1.
Equality forces all conjugates to be one, hence h=1. Thus Z_1 is the
unique nonzero PSD trace minimizer, also in the requested affine
residue. Its uniqueness does not repair its missing global integral
factor.

## 5. Prior scope and the next acquisition obligation

The scalar normalization, local norm-one factors and missing global
word are already the mechanism in
[HERMITIAN_COVARIANCE_GAP.md](../dyadic-single-row/HERMITIAN_COVARIANCE_GAP.md)
and
[COVARIANCE_MINIMUM_AND_IDEAL_TWISTS.md](../dyadic-single-row/COVARIANCE_MINIMUM_AND_IDEAL_TWISTS.md).
The supplied-covariance audit
[HERMITIAN_COVARIANCE_AUDIT.md](../dyadic-single-row/HERMITIAN_COVARIANCE_AUDIT.md)
already explains why restriction to the fixed quartic field raises rank
and trace, while dividing the trace restores fractional coefficients.
Its prescribed-generator branch rejects the particular norm-one moment
in U in polynomial written time. No new rejection algorithm is claimed.

The exact projective parity descent and the identification (7)--(9)
show that imposing the ORIGINAL primitive residue does not remove this
old full-field covariance obstruction. The
[Gaussian affine PSD theorem](GAUSSIAN_AFFINE_PSD_CAPTURE.md)
retains more physical coordinates and a stronger integral image; its
gap-two argument is not contradicted by a point lying only in the
further averaged lattice.

This is not a lower bound on integer-point acquisition, joint class
processing, or a different input-derived correction. The old source is
itself solvable by its known special structure. A successful smaller
quotient would have to retain or acquire the missing original integral
lift information in addition to exact image, positivity, trace and
primitive parity. No such uniform QP supplier is proved here.

For completeness the same comparison holds for every intermediate
dyadic average. For 2<=e dividing n, put

    A_e(F)=(1/e) sum_(j=0)^(e-1)
                    J^(jn/e) F (J^t)^(jn/e).              (10)

This is the average for Q(zeta_(2e)); its exact image has denominator
dividing e and is acquired by the same integer-HNF procedure. Its
rational dimension is D^2/(2e), and every nonzero rational invariant
support is a Q(zeta_(2e))-module of ordinary dimension a positive
multiple of e. Also A A_e=A, so
the residue descent (4) applies to each A_e. For e>2, no nonzero
A_e-invariant PSD tensor of trace less than 2mu(L) can belong to
Lambda_G=Q(Sym_D(Z)): its support has dimension at least e, whereas
the Gaussian capture theorem forces dimension two. In particular
A_e(xx^t) for every shortest original x necessarily exits Lambda_G.
This is an exact integral-image loss from additional averaging, not
a prohibition on a different decoder for the actual image of A_e.

All four full final-copy reviews through (10), Sections 1--5: PASS.
The mathematical body is frozen; publication release is separate.
