# A rank-three canonical quartic piece acquires a quadratic order

For an integral unimodular projective binary dyadic lattice, suppose
the first canonical piece of its fourth invariant power has ring
rank three. Its rank-two dual annihilator has a NONZERO spin-one
commutator. This acquires an intrinsic quadratic etale algebra
compatible with the original Hermitian metric. Its actual multiplier
order has the dimension-only discriminant bound

    D_order^(1/n) <= (2/3) 96^(3/5),
    equivalently 9^n D_order^5 <= 2^(20n).

The conclusion includes nonfree original modules and every dyadic
integrality factor. It uses neither a chosen principal basis nor
an integral real involution. The new assertion is that this PARTICULAR
canonical construction has a nonzero commutator and a controlled
actual order. An unspecified metric-compatible quadratic CM
reinterpretation was already available for any binary input.

The resulting whole-lattice transfer retains every original minimum.
It does not price exact optimization over the acquired order, force
the algebra to be a field rather than split, or require a minimum
to lie at one of its two eigenlines.

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review and returned PASS, including the original-space
covariance and the actual-order construction. No mathematical program,
source call, experiment or replay was run.

## 1. The dual bank and its real structure

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K, and let L be an integral
unimodular projective R-lattice of rank two. Its Hermitian metric H
uses the normalized trace to define the ordinary metric. Put

    Gamma=Gamma_R^4 L,       D_L=det_R L,
    a4=96^(1/5),            delta(M)=nd(M)^2.

Here nd is ordinary covolume to the reciprocal of ordinary rank.
The invariant power has its inherited metric, and

    det(G_Gamma)=96^n,       nd(D_L)=1.

Suppose its first canonical submodule S has R-rank three. It is
saturated and semistable, and delta(S)<=a4. Give Gamma/S its
quotient metric. The actual saturated annihilator

    C=(Gamma/S)^vee subset Gamma^vee

has rank two and its dual metric. Determinants give exactly

    delta(C)^2=delta(S)^3/96 <= a4^(-2).                  (1)

No semistability assertion about C is needed below.

The [determinant-twisted real structure](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
preserves the canonical rational subspace and hence its dual
annihilator. At each embedding choose an H-orthonormal basis of
L. In that basis Gamma^vee=Sym^4(L^vee) has ordinary, unweighted
polynomial coordinates

    F_z(X,Y)=sum_(i=0)^4 z_i X^(4-i) Y^i,
    ||z||^2=sum_(i=0)^4 |z_i|^2/binom(4,i).              (2)

The induced real structure fixes the vectors with

    z4=conjugate(z0),  z3=-conjugate(z1),  z2 real.       (3)

Its fixed real space inside C_K has real dimension two at each
archimedean place. In a general rational determinant chart the
same structure includes the determinant twist. It need only
preserve C_K, not the integral module C. All integrality statements
below concern the original projective modules.

These dual coefficients and the norm (2) are the conventions in
the [rank-four dual note](QUARTIC_RANK_FOUR_DUAL_ANNIHILATOR.md).
Replacing (2) by invariant orbit-sum coefficients would lose the
denominators that matter here.

## 2. The invariant bilinear form and its determinant

The natural symmetric bilinear invariant on the polynomial dual is

    b(z,w)=z0 w4+z4 w0
           -(z1 w3+z3 w1)/4+z2 w2/6.                   (4)

Intrinsically it takes values in D_L^(-4). Its matrix is
antidiagonal with entries 1,-1/4,1/6,-1/4,1. In the real form
(3), b is precisely the real restriction of the Hermitian metric:
in particular b(z,z)=||z||^2. Thus its restriction to C_K is
nondegenerate. The determinant bilinear form is a nonzero map

    (det_R C)^2 --> D_L^(-8)

of pointwise operator norm one. This statement alone does not
claim its integrality.

For two coefficient vectors z,w, let p_ij=z_i w_j-z_j w_i (i<j).
Expansion of the two by two determinant of (4) gives

    Q=det b|span(z,w)
     = p01 p34/2 - p02 p24/3 + p03 p14/2
       -p04^2 + p12 p23/12 - p13^2/16.                 (5)

The local p_ij are exterior-square coefficients. No global
principal generator of det C is assumed.

## 3. The spin-one commutator in the ORIGINAL space

The original binary space is V=L tensor_R K. On Gamma^2 V, in
the orbit basis e1^2, e1 tensor e2+e2 tensor e1, e2^2, the
invariant symmetric pairing with values in D_L^2 has matrix

    B2=[[0,0,1],[0,-2,0],[1,0,0]].

The symmetric polarization of F_z induces on Gamma^2 V the form

    B_F=[[z0,z1/2,z2/6],
         [z1/2,2z2/3,z3/2],
         [z2/6,z3/2,z4]].

Its denominators are retained; no integral polarization is asserted.
Contracting by B2 defines the natural operator

    A(z)=B2^(-1) B_F
        =[[z2/6,z3/2,z4],
          [-z1/4,-z2/3,-z3/4],
          [z0,z1/2,z2/6]].                             (6)

It is an element of End(Gamma^2 V) tensor D_L^(-2).
The orthonormal-source orbit metric on Gamma^2 V is diag(1,2,1).
For vectors satisfying (3), direct substitution shows that A(z)
is selfadjoint in that metric and

    tr A(z)=0,       ||A(z)||_HS^2=||z||^2.

This is the contravariant version of the matrix in the
[automatic rank-two theorem](QUARTIC_RANK_TWO_AUTOMATIC_VANISHING.md).
If a_i=z_i/binom(4,i), it is the conjugate of that note's M(a)
by the isometry [[0,0,1],[0,-1,0],[1,0,0]]. Formula (6) fixes
the original-space action: applying M(a) directly and calling
its two by two spin inverse an operator on V would interchange
the primal and dual covariants.

Let rho be the differential of the symmetric-square representation
of sl(V). A direct multiplication gives

    [A(z),A(w)]=rho(X),
    X=[[-B/2,-C0],[A0,B/2]],

    A0=(2p03-p12)/8,
    B =(8p04-p13)/8,
    C0=(2p14-p23)/8.                                   (7)

For X=[[u,v],[w,-u]], the representation is explicitly

    rho(X)=[[2u,2v,0],[w,0,v],[0,2w,-2u]].

The commutator is zero exactly when the three numerators in
(7) vanish. Define

    A'=2p03-p12,  B'=8p04-p13,  C'=2p14-p23,
    Y=[[0,-C'],[A',B']]=8X+(B'/2) Id.                   (8)

Although the scalar used to shift 8X need not be integral, every
entry of Y is integral in local module coordinates. The shift
does not change the quadratic algebra generated by X or its
eigenlines.

The intrinsic integral statement is a map

    B_line=(det_R C) tensor D_L^4
              --> End_R(L)/R.                          (9)

Here R denotes scalar endomorphisms. Indeed (6) has target
End(Gamma^2 V) tensor D_L^(-2), so its spin-one commutator
has target End(V) tensor D_L^(-4). This proves the twist.
One direct check is useful: under e1'=a e1,e2'=b e2, the three
coefficients A',B',C' scale respectively as a^5 b^3,a^4 b^4,
a^3 b^5. These are exactly the weights of (ab)^4 g^(-1)Yg,
g=diag(a,b), in (8).

Formula (8) proves integrality of the quotient class at every
DVR of R. Under general changes of basis its trace-free part
transforms covariantly by the contraction construction; two local
integral lifts of the same class differ by an integral scalar.
Thus (9) glues also for nonfree L and C, without trivializing
either determinant line.

## 4. A zero commutator contradicts the canonical slope

Suppose (7) is identically zero on the rank-two bank C_K. Then

    p12=2p03,       p13=8p04,       p23=2p14.

The Pluecker relation on indices 0,1,3,4 says

    p01 p34-p03 p14+p04 p13=0.

Substitution in (5) now gives the exact identity

    3Q=4p03 p14-p02 p24-27p04^2.                       (10)

Consequently 3 det(b|C) is an integral NONZERO map
(det_R C)^2 -> D_L^(-8) of pointwise norm three.
Integrality follows directly from (10) in every local basis,
including at the dyadic prime. Nonvanishing follows from the
real positivity of (4) on C_K, not from a genericity premise.

The target line has normalized determinant one. A nonzero
integral image has normalized determinant at least that of its
target. Since nd(det_R C)=delta(C), the norm bound yields

    1 <= 3 delta(C)^2.                                 (11)

But (1) gives 3 delta(C)^2<=3/a4^2<1. The last strict inequality
is exact: 3^5<96^2. This contradiction proves that (7) is
NONZERO for every rank-three first canonical piece.
Only the slope bound (1) was used; C need not itself be a
canonical first piece or a semistable module.

## 5. The actual quadratic algebra and a small generated order

Choose any K-basis of C_K and form (8). Changing that basis
rescales Y modulo scalars. Changing the original K-chart
conjugates this line of operators, with the determinant twist
already accounted for in (9). Therefore

    E=K[Y] subset End_K(V)                              (12)

is intrinsic to C_K.

At an archimedean place take a real orthonormal basis z,w of
the plane (3). The matrices A(z),A(w) are selfadjoint, so their
nonzero commutator is skew-adjoint. The representation rho
preserves the adjoint operation and is injective. Hence X is a
nonzero skew-adjoint trace-zero two by two matrix. Its two
eigenvalues are distinct and its eigenlines are H-orthogonal.
Its discriminant is nonzero. Consequently (12) is quadratic
etale: either a quadratic field over K or K times K.

The span of Id and X is stable under adjoint at each embedding,
so E is adjoint-stable globally. In the field case it is CM
with the positive involution induced by adjoint; in the split
case it is the corresponding CM product algebra.

An integral order can be bounded before taking the full multiplier
order. Let O0 be the preimage in End_R(L) of the image line in
(9). It contains scalar R. Locally, B_line is free of rank one,
and O0=R+R Y for its local integral lift (8). The characteristic
polynomial of Y has integral trace and determinant, so this module
is closed under multiplication. Hence O0 is a quadratic R-order.
Its quotient by R is isomorphic to B_line, since the nonzero
rank-one map (9) is injective.

The actual order is

    O=E intersect End_Z(L),       O0 subset O.           (13)

It is acquired by integer preimage normal forms and retains the
original lattice. Unimodularity makes it stable under adjoint.
An overorder has a discriminant dividing that of the contained
order, with the usual squared-index relation. No maximal-order
saturation of the original lattice is made.

## 6. The explicit discriminant bound

For selfadjoint Hilbert--Schmidt unit matrices A,B,

    ||[A,B]||_HS^2 <= 2.

Diagonalize A with eigenvalues lambda_i. Each term in the left
side is (lambda_i-lambda_j)^2 |B_ij|^2, and
(lambda_i-lambda_j)^2<=2 sum_k lambda_k^2=2.
For the symmetric-square representation of sl_2,

    ||rho(X)||_HS^2=4||X||_HS^2.

For skew-adjoint trace-zero X in dimension two,
|disc(X)|=2||X||_HS^2. Hence on a real unit exterior vector
z wedge w,

    |disc(X)|<=1,       |disc(Y)|<=64.                  (14)

The second bound includes the factor eight in (8): discriminant
is unchanged by scalar shifts and scales quadratically. Its
local coefficient formula is B'^2-4A'C'. It is an integral map
B_line^2 -> R with image disc(O0/R). A complex scalar multiple
of a real exterior vector preserves the same absolute operator
bound, so (14) is the full line norm bound at each embedding.

Since nd(D_L)=1, nd(B_line)=nd(det C)=delta(C). Taking products
over embeddings and using (13) gives

    D_order^(1/n)
       <= N_K(disc(O0/R))^(1/n)
       <= 64 delta(C)^2
        = (2/3) delta(S)^3
       <= (2/3) 96^(3/5),                              (15)

where D_order=N_K(disc(O/R)) is a positive integer. An exact
integer form of the final bound is

    9^n D_order^5 <= 2^(20n).                           (16)

This constant is larger than two. The stronger prime exclusions
for the earlier square and low-rank quartic branches cannot be
transferred here without applying their tests afresh. Neither
field nonsplitting nor unramifiedness is inferred.

## 7. Acquisition, minimum transfer and scope

Gamma has fixed ring rank five. The existing canonical supplier
and exact dual-kernel operations acquire S and C with their
actual integral structures. Formulae (7)--(8), the order (13),
its multiplication table and involution use polynomial written-bit
linear algebra and fixed-degree field arithmetic after that
quasipolynomial source cost. A rational K-basis suffices to
compute E; local integral bases in the proof are not an unpriced
global principalization algorithm. The actual quotient map (9)
and order O0 can also be acquired by integer normal forms.
Every original-bit exponent stays fixed.

Because its eigenlines are orthogonal, the existing
[quadratic-site transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md)
acquires an invertible fractional ideal I over the actual O and
a positive beta with

    L isomorphic to I,
    q(z)=av_E(2 beta z z^dagger).

All original vectors and minima are preserved in ordinary
dimension 2n. In the nonsplit case the equivalent
[projected-image theorem](QUADRATIC_PROJECTOR_MINIMUM_DESCENT.md)
recovers an original minimum from a minimum on the exact
projected site image by vector trace. These statements require
no eigenline minimum-capture premise.

The new input-derived conclusion is nonvanishing of the
commutator, an intrinsic positive-adjoint quadratic algebra,
and the actual-order bound (15). Generic binary CM relabelling
alone does not give that bound. Exact order optimization,
including the joint trace-value and ideal-allocation work for
profile six, remains unpriced in quasipolynomial total time.

This completes the structural quadratic-order reduction for
first quartic rank three. It does not eliminate the squarefree
dual rank-four branch or a full semistable quartic bank, and it
does not complete the global exact-SVP objective.

The matrix and real-structure antecedents are the linked
automatic rank-two and determinant-twist notes. The rank-four
note supplies the polynomial-dual convention and its integral
invariant accounting. The new calculation is (10), its canonical
contradiction, and the integral spin-one order with factor-64
discriminant bound. No tensor-semistability theorem, root-selection
oracle or source experiment is used.

Full saved-text reviews by all four auditors are complete with PASS.
