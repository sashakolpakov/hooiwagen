# The full cubic tensor module and dyadic original-anchor transfer

The entire symmetric-square module of a projective integral selfdual binary
source in the canonical rank-four branch has an acquired weighted unary
representation over its cubic resolvent. An explicitly acting suborder and
an exact dyadic enlargement retain the original arithmetic. Doubling the
metric makes the enlargement integral; it is selfdual when the local
odd-coefficient content is a dyadic unit. Any acquired
K-square in that enlargement yields an original anchor with the norm bound
in (9), without enumerating the glue. A uniform supplier for such a short
square remains open. Shell completion additionally requires the determinant-
line condition stated in Section 5.

**Review status:** author, root, proof auditor and results auditor completed
full saved reviews, including (6a), the extended (7) and (9a), all PASS.
The mathematical source is frozen; only this factual review record followed
the completed final reviews.
No mathematical program, experiment, verifier, build or replay was run.

## 1. Full cubic representation, including projective sources

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K. Let L be the ORIGINAL integral
selfdual projective Hermitian binary module in the canonical rank-four
quartic branch. Put S=Gamma_R^2 L, with its induced integral Hermitian
metric and invariant-orbit convention. In a unitary chart its weights are
1,2,1. Write h_z=H_L(z,z), q_L(z)=av(h_z), and
q_S(v)=av(H_S(v,v)), where av is normalized absolute trace on the real
coefficient field. The acquired spectral cubic E=K[A_b] is etale, with the positive
involution inherited from the adjoint. The acquired resolvent order O3 is
the abstract order of the
[cubic-resolvent construction](CUBIC_RESOLVENT_ORDER_AND_RAMIFICATION.md).

Choose K-independent original words y1,y2. The determinant of
(y^2,A_b y^2,A_b^2 y^2) is a nonzero degree-six homogeneous polynomial in
y: over a spectral splitting field it is a nonzero Vandermonde factor
times the product of three nonzero quadratic covectors. Thus one of the
seven original slopes y=y1+j y2, j=0,...,6, has y^2 cyclic. Define

    B_y:S_K -> E by B_y(a y^2)=a,
    J_y=B_y(S).                                           (1)

This is an acquired E-linear isomorphism. J_y is a full rank-three
R-lattice in E, hence a rank-one module over any acting order; invertibility
over its multiplier order is NOT asserted. This full cubic module is
different from the proper rank-two trace-zero image of quartic evaluations.
The calibration has polynomial written height but need not be short.

Fix a rational determinant frame omega, and write det_R L=D omega. The
determinant pairing B_omega on S_K has, in a compatible binary chart,
B_omega(v,v)=2(v0v2-v1^2). The cubic action is selfadjoint for this bilinear
pairing and adjoint-compatible for the Hermitian metric. Nondegenerate trace
pairing therefore acquires beta in E^+ and delta in E^times such that

    H_S(v,u)=Tr_(E/K)(beta B_y(v) overline(B_y(u))),
    B_omega(v,u)=Tr_(E/K)(delta B_y(v) B_y(u)).             (2)

For example the two trace-linear functionals are obtained by pairing
a y^2 with y^2. Hermitian adjoint compatibility gives beta=bar(beta), and
positive definiteness gives strict positivity of every geometric component.
Nondegeneracy of B_omega gives regular delta. All are acquired by exact
linear algebra; an integral unitary determinant generator is unnecessary.

In the FREE unitary-oriented notation of
[fixed-resolvent profile readout](SEXTIC_FIXED_RESOLVENT_AND_PROFILE_READOUT.md),
put c=theta_y and
rho=h_y^2-U_y, with U_y the published intrinsic Bloch-projector element.
In that notation H=Hess(F), I=I_cl(F), and phi is the generator of
E defined by phi^3-3I phi+J_cl(F)=0.
Then beta=rho/2 and delta=-c/2. Indeed the geometric components of rho are
|q_i(y)|^2, those of c are q_i(y)^2, and the three quadratic covectors q_i
are mutually orthogonal of squared norm two. This proves on ALL S_K

    ||v||_S^2=(1/2)Tr(rho w bar(w)),
    Tr(cw^2)=-2B_omega(v,v)=4(v1^2-v0v2),  w=B_y(v).      (3)

Thus rho is an acquired totally positive element of the real cubic algebra,
not a collection of unpriced square roots. These identities agree with the
classical calibrated biquadratic map in the published free-source note.

## 2. Exact null, scalar-square and original-word filters

For any source in Section 1 define

    theta(v)=-2delta B_y(v)^2,
    gamma(v)=2beta B_y(v)overline(B_y(v)).

A nonzero v has rank one precisely when Tr(theta(v))=0. It is an actual
K-square z^2 precisely when its remaining rank-one scalar is a square in K.
That exact quadratic-root test gives at most two vectors z. Their membership
in the ORIGINAL projective L is checked in its written pseudo-basis.
Nullity alone does not give the scalar-square or original-membership test.
For an original square,

    Tr(theta(z^2))=0,  Tr(gamma(z^2))=2h_z^2,
    q_S(z^2)=av(h_z^2).                                   (4)

Here q_S is normalized ordinary trace of H_S. In a free unitary determinant
frame, theta(z^2) is exactly the earlier theta_z, and for every v one also
has theta(v)bar(theta(v))=gamma(v)^2. In an arbitrary rational determinant
frame theta carries the determinant-square twist; the untwisted modulus
identity is not silently imported.

Equations (1)--(4) give an exact integral weighted unary representation plus
a split quadratic-cone and scalar-square filter. They do not prescribe the
full E-valued Hermitian norm of an unknown solution or supply an arbitrary
weighted CM unary minimizer.

## 3. Exact integral order action and dyadic glue

In a local integral chart and local coefficient-line generator write
F=sum z_i X^(4-i)Y^i. The acquired order O3 has local basis 1,t,t^2,
where its action on S is

    t = [ 0       -z3      -2z4 ]
        [ z1/2     z2       z3/2]
        [-2z0     -z1        0  ].

Every entry of 2t and 2t^2 is integral. Explicitly the rows of t^2 are

    (4z0z4-z1z3/2, 2z1z4-z2z3, -z3^2/2),
    (z1z2/2-z0z3, z2^2-z1z3, z2z3/2-z1z4),
    (-z1^2/2, 2z0z3-z1z2, 4z0z4-z1z3/2).

It follows intrinsically that

    R+2O3 subset Mult(S),
    S subset M:=O3 S subset (1/2)S.                       (5)

The published local coordinate changes are t'=unit*t+integral scalar.
Thus (5) glues for the projective module and coefficient line, without
global generators. The full O3 acts on S away from two. This is an acting
suborder, not equality with the multiplier order, nor invertibility over
that order. M and its original submodule S are acquired by multiplication
and HNF, with fixed-polynomial written-bit cost.
The inherited metric on M is generally nonintegral; integrality in the
weighted representation refers to the original S and J_y.

There is an exact local index. Let pi=1-zeta_(2n), v_pi(2)=n, and put
a=min(v_pi(z1),v_pi(z3),n). Modulo 2,

    2t = e_mid (z1,0,z3),
    2t^2 = (-z3,z2,-z1)^T (z1,0,z3).

The image of 2M/2S is the row-content ideal pi^a times the span of e_mid
and the second displayed column. Subtract the middle component of that
column. Its remaining outer vector has content pi^a, disjoint from the
middle support. Consequently the two elementary lengths are n-a and
max(n-2a,0), so

    [M:S]=2^((n-a)+max(n-2a,0)) <= 2^(2n).                 (6)

This is independent of local choices because it computes the intrinsic
quotient. Equivalently, modulo 2 the odd coefficient pair transforms by
a unit times an invertible Frobenius-square GL2 matrix. No enumeration of
this possibly exponential quotient is used.

### The doubled metric is integral, with an exact dual defect

The acquired order is adjoint-stable. For a,b in O3 and u,v in S,

    2H_S(au,bv)=H_S(2b^dagger a u,v) in R,

because 2O3 preserves S. By linearity, M with H_tilde=2H_S is integral.
The ORIGINAL inherited H_S on M need not be integral. Let d=log_2[M:S]
be given by (6). Then

    |M^#_(H_tilde)/M|=2^(4n-2d).
    If a=0, then d=2n and (M,H_tilde) is selfdual.          (6a)

The dual is the R-Hermitian dual; the displayed number is its ordinary
integer quotient size. For normalization, selfduality of L and the local
symmetric-square weights 1,2,1 give |S^#_(H_S)/S|=N(2R)=2^n.
Equivalently its ordinary normalized-trace Gram determinant is 2^n: R has
an orthonormal power basis for its coefficient metric. Doubling a metric
in ordinary rank 3n multiplies the determinant by 2^(3n); passing to an
index-2^d overmodule divides it by 2^(2d). This proves (6a), also in
projective local charts. The entire dual defect is dyadic.

In the selfdual case the actual multiplier order of M is adjoint-stable:
an operator preserving M has adjoint preserving M^#=M. It contains O3,
so its trace discriminant divides disc(O3) by the usual square-index
formula. This supplies an acquired integral selfdual weighted unary cubic
module in that case, without asserting invertibility over its multiplier
order or acquiring a short K-square tensor.

## 4. Both quadratic maps land in the actual codifferent

Let O3^vee be the R-trace dual of O3. In the projective source
B_omega(S,S) subset D^2. Equations (2) and (5) give, for a in O3 and v in S,

    Tr(a gamma(v))=H_S(2av,v) in R,
    Tr(a theta(v))=-B_omega(v,2av) in D^2.

These constraints extend unchanged to the ENTIRE order closure M.
Indeed E is B_omega-selfadjoint, so for a,b in O3 and u,v in S,
2B_omega(au,bv)=B_omega(2ba u,v) lies in D^2. Thus
2B_omega(M,M) subset D^2. Since O3 preserves M, for v in M and a in O3
one has Tr(a gamma(v))=2H_S(av,v) in R and
Tr(a theta(v))=-2B_omega(av,v) in D^2. Consequently

    gamma(M) subset O3^vee,
    theta(M) subset D^2 O3^vee.                           (7)

No new scaling of theta or gamma is used. This is stronger than a
pure-square-only value formula on S. The Hermitian
reading needs no determinant trivialization. The theta twist cannot be
discarded for a general projective determinant line.

There is also a direct coefficient check in a free unitary chart. For

    R_f(T)=T^3-z2 T^2+(z1z3-4z0z4)T
           +(4z0z2z4-z0z3^2-z4z1^2),

one has phi=3t-z2, phi^2-I=3R_f'(t). The quartic
D_f=(4z2F+H/3)/3 has integral coefficient tuple

    (4z0z2-z1^2, 8z0z3, 16z0z4+2z1z3,
     8z1z4, 4z2z4-z3^2).

Consequently

    theta_z=(4tF(z)-D_f(z))/R_f'(t) in O3^vee.             (8)

The local monogenic codifferent is R_f'(t)^(-1)O3. There is no extra
factor three in (8). This uses local integral charts and their actual
coefficient lines; it is not an integrality claim in a maximal cubic order.
Likewise gamma is nonnegative componentwise, but its codifferent membership
does not make the individual components integral or enumerate their slice.

## 5. A square in the enlarged module supplies an original anchor

Put i=zeta_(2n)^(n/2). Suppose a NONZERO acquired v in M is a K-square
z^2. Since 2v lies in S and
(1-i)^2=-2i, the tensor ((1-i)z)^2 is in S. In any local basis of L its
diagonal coordinates are squares of the coordinates of (1-i)z. Integral
closedness forces those coordinates to be integral. Thus

    (1-i)z in L,
    q_L((1-i)z) <= 2 sqrt(q_S(v)).                        (9)

With the integral doubled metric of (6a), write q_tilde(v)=2q_S(v).
The same anchor bound is

    q_L((1-i)z) <= sqrt(2 q_tilde(v)).                    (9a)

The inequality is Jensen applied to the positive Hermitian value h_z.
This gives a factor-two anchor transfer without enumerating the dyadic
glue. It is not equality of minima. A merely null tensor only gives
lambda*z^2 for a scalar lambda; no bound for that scalar is inferred.

For an original q_L(z)<=6, the
[fixed-mean Cohen profile theorem](COHEN_SPARSE_POSITIVE_PROFILES.md) bounds
q_S(z^2)=av(h_z^2) by a constant independent of n. Its complete fixed-six
profile bank is already priced. Hence a bounded or suitably polylogarithmic
K-square tensor anchor in M supplies an original anchor. The existing
[symmetry-shell completion](../../SYMMETRY_SHELL_MEASUREMENTS.md) additionally
requires a known integral isometric
embedding of the determinant line into the coefficient lattice R. This is
automatic and acquired for free selfdual binary sources; the projective
anchor-transfer theorem does not automatically supply that extra condition.
No tensor-anchor acquisition is proved here.

## 6. Exact acquisition question and prior scope

All fields, orders, modules, maps, beta, delta, equations and finite tests
above are acquired with a fixed polynomial exponent in written input bits
after the previously priced canonical source and calibration. The exact
order action and (9) remove the need to enumerate dyadic gluing after a
suitable square is acquired. They do not replace the source by a free or
maximal ideal, assert invertibility, or call an arbitrary weighted CM SVP
oracle.

There is a precise limitation on using order multiplication as a conic
transport. For a in E^times, multiplication by a preserves the ENTIRE
nondegenerate conic Tr(delta w^2)=0 if and only if a^2 is in K^times.
Indeed the two quadratic forms defining the same smooth projective conic
must be proportional. Nondegeneracy of the trace pairing then forces
delta a^2=lambda delta, hence a^2=lambda. The converse is immediate. In a
cubic FIELD this implies a in K, since K(a)/K has degree dividing both two
and three. In the other cubic etale types only component signs are added
modulo K-scalars. This does not prohibit adaptive or nonlinear operations;
it shows exactly why the acquired nonscalar order action by itself is not
a group action producing all null tensors from the calibration.

The positive target is an input-derived quasi-polynomial bank in the ACTUAL
full cubic module B_y(M), containing a nonzero w for which
B_y^(-1)(w)=z^2 has bounded or polylogarithmically bounded tensor energy
whenever L contains an original word
of energy at most six, with all failed supports, profiles, roots and their
written heights charged. The known sparse-profile theorem bounds h and its
fixed moments. The sparse-dictionary and RANSAC priors process supplied
supports and certified equations; they do not yet prove a useful support
exists for this cubic null/square system. Nothing here excludes such a
sparse or mixed tensor acquisition theorem.

The [sparse tensor/RANSAC continuation](SPARSE_TENSOR_RANSAC_CONTINUATION.md)
and [dictionary acquisition](SPARSE_TENSOR_DICTIONARY_ACQUISITION.md) price
the written-support operations used in this comparison. The cubic order
and fixed-resolvent sources linked above credit the classical algebraic
constructions, including calibrated biquadratic descent from
Cremona--Fisher Lemma 1. The present composition acquires the full weighted
cubic tensor module, its acting suborder and its exact dyadic/anchor
interface. No novelty is claimed for the finite supplied-reading decoder
or supplied-support RANSAC.
