# A spectral pair bank and a bounded-order reducible rank-four branch

The U-real dual quartic in the rank-four canonical branch has a
separable cubic spectral resolvent. Its three geometric eigenlines
give three orthogonal pairs of binary directions, acquired by
fixed-degree field arithmetic. If that cubic is reducible over the
real base field, one pair is already defined over K. Its ACTUAL
quadratic multiplier order has discriminant root strictly below
2^15, independently of the original input height.

The bounded-order assertion uses an integral adjugate map on the
actual invariant square and a bound on its largest canonical slope.
No eigenvector coefficient-height guess, free determinant line,
tensor-semistability theorem or additional marked source call is
used. This is an arithmetic improvement over generic quadratic
relabelling, not an exact unary optimization theorem.

If the cubic is irreducible, the spectral pairs are defined over
a cubic real extension. Their exact projected images still admit
minimum descent, but have only the original rational rank inside
the larger spectral line. The membership constraints cannot be
discarded by replacing such an image with a full order ideal.

The root, author, proof auditor and as-of auditor completed full
saved-text reviews of the spectral construction and the Section 5
scalar-stabilizer addendum, and returned PASS.
The final cost paragraph
uses the subsequent complete quadratic-etale menu, including its
split endpoint pretest. No mathematical program, experiment,
source call or replay was executed.

## 1. The actual dual quartic and its real form

Let K=Q(zeta_(2n)), R=O_K, F=K^+, n>=4 dyadic, and let L be
an integral unimodular projective R-lattice of rank two with positive
Hermitian form H. Set V=K L and D_L=det_R L. Suppose the first
canonical piece S of Gamma_R^4 L has rank four. Its saturated
dual annihilator is the projective line

    C=(Gamma_R^4 L/S)^vee,
    delta(C)=nd(C)^2 <= 96^(-1/5)=1/a4.

The [dual-annihilator theorem](QUARTIC_RANK_FOUR_DUAL_ANNIHILATOR.md)
proves that its nonzero quartic generators are squarefree and
have nonzero cubic invariant J. The actual dual convention is

    f(X,Y)=sum_(i=0)^4 z_i X^(4-i)Y^i,
    a_i=z_i/binomial(4,i).                              (1)

The z_i are values on invariant orbit sums, not their tensor
coefficients.

Choose a rational determinant frame omega of norm d>0. The
[determinant twist](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
gives rational semilinear involutions

    U_2=d Gamma^2(T_0),       U_4=d^2 Gamma^4(T_0).

The dual involution preserves C_K. Choose a nonzero dual-fixed
generator f by the exact Hilbert-90 step. This does not
principalize the integral line C, nor make the normalized
involutions integral. The fixed space

    W=(Gamma_K^2 V)^(U_2)

has dimension three over F and is acquired by F-linear equations
using K=F+Fi. Its inherited metric is positive symmetric.

## 2. The rational selfadjoint operator and cubic

The determinant pairing B_(2,omega) on Gamma_K^2 V has matrix

    [ 0  0  1 ]
    [ 0 -2  0 ]
    [ 1  0  0 ]

in a K-basis with determinant omega. Let B_f(u,v) evaluate f
on the symmetric average of u tensor v. Its entries in the
quadratic orbit basis are

    (B_f)_(ij)=binomial(2,i)binomial(2,j) a_(i+j).

The natural operator A=B_(2,omega)^(-1)B_f is therefore

    A = [ z2/6    z3/2     z4    ]
        [ -z1/4   -z2/3    -z3/4 ]
        [ z0      z1/2     z2/6  ].                     (2)

This is the covariant action on quadratic tensors. A transposed
formula for a dual action requires its corresponding coordinate
transport and must not be substituted silently.

On W, B_(2,omega)=H_2/d and B_f is real symmetric. Thus A
preserves W and is H_2-selfadjoint. It has trace zero. Put M=A/d;
this positive scalar normalization leaves its eigenspaces unchanged.
In an orthonormal oriented chart d=1, the fixed quartic obeys
a4=bar(a0), a3=-bar(a1), a2 real. Conjugating (2) by the
quadratic metric diag(1,sqrt(2),1) makes selfadjointness explicit,
and gives ||M||_HS^2=||f||^2. This chart proves identities only;
it is not a field-valued orthonormalization step.

In the rational omega-chart put

    I_omega=a0 a4-4a1 a3+3a2^2,
    J_omega=a0 a2 a4+2a1 a2 a3-a0 a3^2-a4 a1^2-a2^3,
    iota=I_omega/d^2,       jmath=J_omega/d^3.

Direct determinant expansion gives

    chi(T)=det(T-M)=T^3-iota T-2 jmath in F[T],
    disc(chi)=Delta_omega(f)/(64d^6).                   (3)

Here Delta_omega(f)=256(I_omega^3-27J_omega^2) is evaluated
in the same determinant trivialization. At every real embedding
of F the three roots are real, by selfadjointness. They are
distinct and nonzero by the dual-annihilator theorem. The cubic
resolvent and spectral identities are classical; their exact
composition with this acquired dual line is the operation used
here.

## 3. The finite orthogonal-pair bank

Factor chi over F. For each irreducible factor h form the abstract
field F_h=F[T]/(h), with distinguished root lambda. Its degree
e=[F_h:F] is at most three, and it is totally real. Put K_h=K F_h;
then [K_h:K]=e, since a totally real field meets the quadratic
CM extension K/F only in F.

The kernel of M-lambda on W tensor_F F_h is a line. A three-by-three
solve gives a nonzero generator g. It is U_2-real. In unitary
coordinates its tensor symbol satisfies

    f_g(X,Y)=aX^2+2bXY+cY^2,
    c=bar(a),       b=-bar(b),
    ac-b^2=|a|^2+|b|^2>0.                              (4)

It therefore has two distinct coefficient-factor directions.
The antiunitary exchanges them, making them H-orthogonal at
every embedding. Their primal ZERO-equation is

    f_g(-Y,X)=cX^2-2bXY+aY^2.

The coefficient-factor and zero-equation conventions are thus
kept separate. The diagonal algebra is acquired without a
quadratic-root choice by

    N_g=[ b  -a ],       N_g^2=(b^2-ac)I,
        [ c  -b ]
    A_h=K_h[N_g].                                      (5)

It is quadratic etale and adjoint-stable. It is a CM field if
nonsplit and a product of two CM fields if split. One abstract
field for each factor h represents all conjugate eigenvalues;
across their embeddings these are exactly the three geometric
eigenlines and their pairs. No simultaneous splitting field is
needed.

A reducible cubic has a linear factor, so it supplies at least
one pair over K itself. If the cubic is irreducible, it remains
irreducible over the quadratic field K/F, and its eigenvalue
field has degree three. The original minimum is not asserted
to lie on any individual geometric direction.

## 4. An actual bounded-discriminant order when the cubic is reducible

Take an F-rational eigenvalue and let G be the saturated
R-line in Gamma_R^2 L on its eigenline. Write

    B=C tensor_R D_L^2,
    nd(B)^2=delta(C).

Formula (2) gives a basis-independent integral map

    12A:B --> End_R(Gamma_R^2 L).                       (6)

Indeed all displayed denominators divide twelve in a local
R-basis; the D_L^2 twist is exactly the determinant covariance
of B_(2,omega)^(-1)B_f. The local maps therefore glue for
nonfree L and C.

For b in B let alpha(b) be the eigenvalue of 12A_b on G_K.
Since 12A_b preserves the actual square lattice, it preserves
its saturated intersection G with that eigenspace. An
endomorphism of a projective R-line is an R-scalar. Thus

    alpha:B --> R

is integral. Form the adjugate

    Q_b=adj(12A_b-alpha(b)I).

The three eigenvalues are distinct, so Q_b is nonzero of rank
one for b!=0, with image G_K. It is coefficient-integral and
homogeneous of degree two in the ONE-dimensional line B.
Consequently it defines the integral map

    Q:B^2 tensor_R Gamma_R^2 L --> G.                   (7)

No polarization denominator occurs: changing a local generator
of B by u multiplies Q by u^2, which is precisely the transition
law of B^2. Saturation ensures the integral image lies in G.

For a unit real b, let lambda_1,lambda_2,lambda_3 be the
trace-zero eigenvalues of A_b. Their squares sum to one.
For the chosen eigenvalue lambda_1,

    (lambda_2-lambda_1)(lambda_3-lambda_1)
      =3lambda_1^2-1/2,
    |3lambda_1^2-1/2|<=3/2.

The last inequality uses lambda_1^2<=2/3. Scaling by twelve
therefore bounds the operator norm in (7) by

    ||Q|| <= 12^2 (3/2)=216                            (8)

at every embedding. Complex scalar multiples of the real line
give the same bound with the appropriate squared source norm.

There is a uniform largest-slope bound

    delta_max(Gamma_R^2 L)<=2.                          (9)

To prove it, use original selfduality and local orbit weights
1,2,1. The dual square metric has weights 1,1/2,1; twice that
metric is integral on the actual dual lattice, including for
projective L. Every ordinary sublattice in this doubled metric
has integral positive Gram determinant at least one. Thus the
least dual squared slope is at least 1/2, proving (9) by
duality. This is the degree-two instance of the earlier
[dual-denominator slope bound](BALANCED_TENSOR_WEAK_WORD_READOUT.md).

Line twisting in (7) multiplies every squared slope by
delta(C)^2. Dualizing its nonzero integral map to a line,
or applying the corresponding quotient bound, gives

    delta(G) <= 216^2 delta(C)^2 delta_max(Gamma_R^2 L)
             <= 2*216^2 delta(C)^2.                    (10)

For precision, the dual map injects G^vee into the dual of the
domain with operator norm at most 216. Its image has normalized
determinant at least the least dual slope. This proves (10)
even when the original map is not surjective integrally.
Saturating its target only decreases the determinant. No
integral generator of B or G is assumed.

Apply the integral quadratic tensor map (5) intrinsically as
G tensor_R D_L^(-1) --> End_R(L). Locally R+R N_g is an
order by its quadratic characteristic equation; these local
orders glue. The discriminant of this generated order is the
image of the quadratic map

    g |--> 4(b^2-ac).

On the U_2-real line its absolute value is 2||g||^2 in unit
determinant coordinates. Since nd(D_L)=1, its absolute
discriminant root is at most 2 delta(G). The ACTUAL multiplier
order O=A_h intersect End_Z(L) contains the generated order,
so its discriminant divides the generated discriminant by the
square of the order index. Consequently

    (N_(K/Q) disc_R(O))^(1/n)
       <= 2 delta(G)
       <= 4*216^2 delta(C)^2
       <= 186624/96^(2/5)
       < 31104 < 2^15.                                (11)

The strict comparison uses 96^(2/5)>6, equivalently 96^2>6^5.
This is a dimension-only root bound for the actual order;
its numerical discriminant can still be exponential in n.
If the invariant square is semistable, (9) may instead use
2^(1/3), giving the sharper bound 216^2*2^(4/3)delta(C)^2.
That refinement is not needed for (11).

## 5. Exact projected images and the extension-degree cost

For any cubic factor field K_h, let A_h be its quadratic etale
site algebra and sigma its nontrivial automorphism over K_h.
On V_A=A_h tensor_K V there are tautological orthogonal
projectors P_+ and P_-, exchanged by sigma. For an element
theta separating the two sites,

    P_+=(A_theta-sigma(theta)I)/(theta-sigma(theta)),
    P_-=1-P_+.

Use the extended Hermitian form and normalized average over
A_h, with total dimension 2en even for a product algebra.
Retain only the ACTUAL ORIGINAL IMAGE

    M_h=P_+L.

For x in the original V_K, orthogonality and conjugation give

    P_+x+sigma(P_+x)=x,
    q_A(P_+x)=q_K(x)/2,
    Tr_(A_h/K)(P_+x)=e x.                              (12)

Relative trace A_h/K_h is therefore an exact inverse on the
image; full trace A_h/K must be divided by e. The image basis
has Gram G_original/2, or G_original after doubling the metric.
Every minimum of this actual image recovers an original minimum,
with no capture assumption. This is the
[projector minimum theorem](QUADRATIC_PROJECTOR_MINIMUM_DESCENT.md)
with the additional field-degree bookkeeping.

In the split case A_h=K_h times K_h, the tautological rank-one
A_h-module has one line in EACH factor. P_+ records the two
paired projections in these factors and sigma exchanges them.
It is not projection onto one K_h-line while discarding the
other. This explains injectivity in the etale formulation.

The ordinary rank of M_h is always 2n. A free rank-one A_h-space
has rational dimension 2en. For e>1 the image is a proper
rational subspace lattice, not a full fractional ideal of an
A_h-order. Multiplication by K_h or A_h need not preserve it.
The original image basis, or its exact rational support and
integral membership equations, must be retained. Replacing it
by O_(A_h)M_h can add points and change the minimum.

For e=1 the image is full, and its multiplier order is the
actual quadratic order bounded in (11). The existing whole-lattice
CM-order transfer applies, including its original-word inverse.
For e>1, (12) still prices descent but supplies no full unary
CM-order solver interface. An arbitrary scalar extension of L
to K_h is also a different lattice; the special orthogonal
coefficient identity for the next dyadic extension cannot be
assumed for this cubic extension.

### The irreducible image has exactly the original scalar multipliers

Suppose chi is irreducible, so e=3. Set W_h=P_+V_K inside the
tautological rank-one A_h-space, and define its scalar stabilizer

    D_h={a in A_h : a W_h subset W_h}.                   (13)

Then

    D_h=K,
    {a in A_h : a M_h subset M_h}=R.                    (14)

Here the second equality concerns the ACTUAL lattice M_h=P_+L,
not an A_h-saturation or its rational extension.

To prove the first equality, D_h is a finite commutative reduced
K-algebra, since it is a subalgebra of the quadratic-etale algebra
A_h. Its action on the two-dimensional K-space W_h is faithful:
W_h spans the ambient rank-one A_h-space after scalar extension.
A faithful representation of a product of finite field extensions
must contain each simple constituent, so its K-dimension is at
least the algebra dimension. Thus dim_K D_h<=2. This uses
commutativity and reducedness, not a dimension assertion for
arbitrary matrix subalgebras.

For a in D_h, transport multiplication through P_+ to obtain
B_a in End_K(V_K). Extending the resulting identity to A_h gives

    P_+ B_a=a P_+,
    P_- B_a=sigma(a) P_-.                              (15)

The second identity is the sigma-conjugate of the first; B_a has
entries in K. If a=sigma(a), summing (15) gives B_a=a Id, which
forces a in K. Otherwise the two spectral eigenvalues are
distinct at every geometric component. Indeed a nonzero difference
in one component makes B_a nonscalar, and its K-valued quadratic
characteristic discriminant then stays nonzero at every embedding.
The chosen orthogonal pair is therefore exactly the eigenpair of
this nonscalar K-endomorphism.

Consequently that unordered pair is K-defined. Its mixed quadratic
tensor line is K-defined as well, and it is precisely the spectral
eigenline g used in (4)--(5). A nonzero K-vector in this line is an
eigenvector of the original operator M over K. Its eigenvalue
therefore belongs to K. Selfadjointness at every embedding places
that eigenvalue in F=K^+, contradicting irreducibility of chi over F.
Thus no a outside K occurs, proving D_h=K.

For the second equality, any scalar preserving M_h preserves its
rational span and hence belongs to K. Transport it back to L. Its
integer matrix on the full original lattice makes it integral over
Z, so it belongs to the maximal order R of K. Conversely R already
preserves L and M_h. This proves (14) without any ideal-class or
free-basis assumption.

The scalar stabilizer and its integral order can also be obtained
directly by rational linear equations and integer normal forms in
the acquired image basis, with polynomial written-bit cost. The
lemma identifies their exact answers in the irreducible branch.
It neither proves that this canonical branch occurs nor excludes
it. It rules out a full unary-ideal reinterpretation through scalar
multiplication in this spectral algebra while retaining the actual
image; other input-derived structures and optimization methods are
not restricted by this statement.

## 6. Written cost, prior operations and remaining scope

The separate [cubic-order audit](CUBIC_RESOLVENT_ORDER_AND_RAMIFICATION.md)
now acquires an adjoint-stable ABSTRACT order in the spectral cubic
algebra by congruence HNF and one product step. Its relative discriminant
root is at most 32/96^(3/5)-j_n^(2/n)/27, with j_n=4 for n=2 mod6
and j_n=2 for n=4 mod6. The invariant norm congruence modulo nine,
Horie's theorem and the odd-prime costs exclude the irreducible branch
for n=4 and 8. They give no exclusion for arbitrary n. The cubic order
need not act integrally on Gamma^2 L and does not alter the exact
scalar-stabilizer result (14) for the original projected image.

Starting from the priced canonical C, all new matrices have
fixed size over fields of degree O(n). Exact Hilbert-90, the
fixed-real-space equations, cubic factorization, eigenline
nullspaces and the quadratic etale algebras have polynomial
written-bit cost, with a fixed exponent of the original input
length. One abstract field is used for each irreducible factor;
there is no unpriced simultaneous splitting-field construction.
In the irreducible cubic case a nonsplit site field has degree
six over K, and the proper-image rank constraint in section 5
is part of its explicit data.

For a rational eigenvalue, saturation acquires the ACTUAL G by
integer normal forms. The ideal-twisted maps (6)--(7), their
images, and the full multiplier order are likewise acquired by
field linear algebra and integer normal forms. Their numerical
indices are not enumerated. The adjugate proof bounds the order
discriminant intrinsically and does not assume a short chosen
generator of C, B or G.

The [binary-form descent](../../BINARY_FORM_DESCENT.md) already
prices coefficient-integral binary forms and number-field
factorization. The [quadratic canonical branch](QUADRATIC_CANONICAL_ENDPOINT_BRANCH.md)
already reads orthogonal pairs from U_2-real quadratic tensors.
The determinant twist, the doubled-dual slope estimate, adjugate
projection and line-quotient inequality are existing or standard
operations. The new composition is the spectral bank and the
bounded-order guarantee (11) for its rational-eigenvalue branch.

The smaller endpoint discriminant bounds are not automatically
inherited by these pairs: those bounds required the relevant
saturated endpoint bank itself to be a canonical piece. The
adjugate argument establishes its own weaker bound (11).
In particular it does not exclude three, force splitting, or
make the numerical conductor quasipolynomial.

For the reducible cubic, the actual ideal and metric of the
[whole-lattice transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md)
preserve every original word and minimum. The bound (11) gives
D<2^(15n), sufficient for the dimension-controlled EXPONENTIAL
fallback in the complete quadratic-etale
[codifferent value menu](TRACE_PROFILE_CODIFFERENT_MENU.md).
In the split case, its polynomial endpoint pretest handles words
with a zero component; the value and ideal steps then cover all
regular words in either algebra. The complete cost is
2^(O(n^2)) poly(beta_in), with a fixed original-bit exponent.
The bound does not improve this fallback to quasipolynomial time.
In the profile-six query, selecting and realizing gamma=beta z z^dagger
in the actual codifferent with gamma>>0 and relative trace six,
including original-order ideal allocation, still needs a better
total bound.

For the irreducible cubic, exact image optimization in (12) has
the original Gram up to a scalar and retains additional rational
support constraints inside the larger field. A useful algorithm
must exploit the acquired spectral structure while retaining
those constraints. No such quasipolynomial optimizer is proved
here, and the rank-four global branch is not completed.

Full saved-text reviews of the spectral construction and the Section 5
scalar-stabilizer addendum: root, author, proof auditor and as-of
auditor all PASS. The mathematical text is frozen.
