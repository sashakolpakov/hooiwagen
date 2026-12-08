# Binary interval bounds and a ternary quartic support functional

For every real ternary quartic p satisfying 0<=p<=M q^2, where
q=x^2+y^2+z^2, the squared Bombieri norm obeys

    ||p||_B^2 <= [(14+54 sqrt(6))/25] M^2.             (1)

The constant is approximately5.8509. This improves the previously proved
49/8, but remains above27/5 and16/3. The proof combines an exact support
functional for the positive interval with the established gradient
estimate. A separate binary argument gives the sharp8/3 bound and a
sharp necessary condition on the cubic jet at a ternary maximum.

The author, root agent, Socratic peer and as-of auditor completed full
saved-text review of this publication copy and returned PASS, including
the exact support functional, dual-cone argument and combined constant.
No mathematical program, experiment, source call, verifier, import or
build was executed.

## 1. Norms and direct antecedents

For degree d homogeneous polynomials, use

    <sum c_alpha x^alpha, sum b_alpha x^alpha>_B
       =sum_(|alpha|=d) c_alpha b_alpha / binomial(d;alpha).

The [positive-quartic and matrix note](POSITIVE_QUARTIC_COMPLEX_NORM_AND_MATRIX_BOUNDS.md)
proves equality of the real and complex sphere suprema for nonnegative
quartics, the gradient estimate, and the generic ternary49/8 bound.
Its16/3 bounds assume the indicated traceless two-square or centered-disk
subclasses. Those subclass hypotheses are not imposed here.

The SOS existence result used below is Hilbert's theorem that a
nonnegative real ternary quartic is a sum of three real quadratic squares.
See [Pfister--Scheiderer, An elementary proof of Hilbert's theorem on
ternary quartics](https://arxiv.org/abs/1009.3144). We use existence of real
positive semidefinite Gram matrices, without assuming rational SOS factors
or an arithmetic factorization algorithm.

Normalize M=1 unless stated otherwise. M=0 is immediate; for M>0 apply
the proof to p/M. The binary arguments use q=y^2+z^2.

## 2. The sharp binary interval bound

For every real binary quartic c,

    0<=c<=(y^2+z^2)^2  implies  ||c||_B^2<=8/3.       (2)

The feasible coefficient set is compact and convex, and the convex
squared-norm objective has an extreme-point maximizer. A nonnegative
binary quartic with two distinct projective zeros is a nonnegative
multiple of the square of their product. A zero of order four also
forces a square. Thus, if neither c nor its complement is a square,
each has at most one projective zero, of order two.

The combined contacts impose at most four linear value/derivative
conditions on the five-dimensional quartic space. A nonzero quartic h
satisfying them has bounded ratio to each form near its respective
zeros. Away from the zeros the denominators have a positive lower
bound. Hence c+epsilon h and c-epsilon h both remain in the interval
for small positive epsilon, contradicting extremality. An extreme
point has c or its complement a quadratic square.

Orthogonally diagonalize that square as (a y^2+b z^2)^2. Its cap gives
|a|,|b|<=1, and its squared norm is

    a^4+b^4+(2/3)a^2b^2<=8/3.

The complement has squared norm

    R=(1-a^2)^2+(1-b^2)^2+(2/3)(1-ab)^2.

At fixed |a|,|b| the worst sign has ab<=0. Put x=|a|, y=|b|.
Using x^4<=x^2 and y^4<=y^2 gives

    8-3R>=3(x-y)^2+2xy(1-xy)>=0.

This proves(2), sharply at q^2 and4y^2z^2. The contact argument uses
RP1; it is not a classification of extreme ternary quartics.

## 3. A maximum-point reduction and a sharp jet inequality

Normalize a nonzero ternary p to maximum one and choose a maximizing
direction e1. Its tangent derivative vanishes. Diagonalizing the tangent
quadratic coefficient gives

    p=x^4+x^2 A(y,z)+x B(y,z)+C(y,z),                 (3)

where A is diagonal quadratic, B cubic and C quartic. Put r^2=y^2+z^2.
Restriction to x=0 gives 0<=C<=r^4, hence ||C||_B^2<=8/3. The complement
is x^2(2r^2-A)-xB+(r^4-C). For unit w=(y,z), its quadratic discriminant
condition and positivity of p at x=1,-1 give

    B(w)^2<=4(2-A(w))(1-C(w)),  -2<=A(w)<=2.          (4)

The additional condition t^4+A(w)t^2+B(w)t+C(w)>=0 for all real t
is retained; the displayed necessary conditions do not replace it.

The binary restriction through e1 lies in the exposed interval face
whose value there is one. Its extreme points are still squares or
complements of squares from section2. For a square, the missing x^3
term in(3) forces B=0. A complement square has the form

    (x^2+r^2)^2-(b xr+c r^2)^2.

The quadratic b xr+c r^2 has operator norm at most one exactly when
b^2<=4(1-|c|). Thus A=2-b^2 and B=-2bc satisfy

    |B|<=f(A):=(2+A)sqrt(2-A)/2,  -2<=A<=2.

The function is concave: f''(A)=(3A-10)/(8(2-A)^(3/2))<0 in the
open interval. The region |B|<=f(A) is convex, so the inequality holds
throughout the face. Homogenizing yields the sharp necessary jet bound

    B(y,z)^2 <= (2r^2-A(y,z))(2r^2+A(y,z))^2/4.       (5)

The complement-square family attains the scalar bound. In particular
B(w)^2<=64/27, with scalar maximum at A=2/3. An eigenvalue -2 of A
forces B to vanish to order at least two along its eigenline; an
eigenvalue +2 forces order at least one.

Different x-degrees are Bombieri-orthogonal, giving exactly

    ||p||_B^2=1+||A||_B^2/6+||B||_B^2/4+||C||_B^2.  (6)

For B=0, (2) and(4) give ||p||_B^2<=5. No reduction of arbitrary
ternary p to B=0 is known here. The proof of(1) below does not require
eliminating B.

## 4. An exact ternary support functional

For 0<=p<=q^2 and any real symmetric3 by3 matrix A, let q_A(x)=x^T A x.
Then

    <p,q_A^2>_B <= [2 tr(A^2)+(tr|A|)^2]/3.          (7)

This is the exact maximum over the interval for each fixed A.
Diagonalize A with eigenvalues a_i and average p over coordinate sign
changes. The functional and both interval constraints are unchanged.
Apply Hilbert's theorem to p and q^2-p and average their Gram matrices
over the same signs. In the normalized quadratic features

    (x_1^2,x_2^2,x_3^2,sqrt(2)x_2x_3,
      sqrt(2)x_1x_3,sqrt(2)x_1x_2),

their sum has the form

    diag(C,1-C_23,1-C_13,1-C_12),
    C>=0, C_ii=1.

Write the Gram for p as diag(P,gamma_23,gamma_13,gamma_12), with
0<=P<=C and0<=gamma_ij<=1-C_ij. The functional matrix for q_A^2
has first block

    (a a^T+2 diag(a_i^2))/3 >=0

and remaining diagonal entries2a_i a_j/3. For fixed C its maximum
takes P=C, gamma_ij=1-C_ij for a_i a_j>0, and zero for a_i a_j<0.
The remaining opposite-sign terms are maximized simultaneously by
C_ij=sign(a_i)sign(a_j). The maximum is

    sum_i a_i^2+(2/3)sum_(i<j)|a_i a_j|,

exactly the right side of(7). Zero eigenvalues follow by continuity.
The polynomial (sum_i sign(a_i)x_i^2)^2 attains it. Sign averaging
maximizes one linear functional; it does not preserve or upper-bound
the squared norm of an arbitrary p.

## 5. Dual-SOS and gradient bounds

One also has

    <q^2,q_A^2>_B=[2 tr(A^2)+(tr A)^2]/3.

The largest ratio of(7)'s right side to this expression is

    lambda=(7+2 sqrt(6))/5.                           (8)

For a mixed sign pattern, fix the sum of the two eigenvalues of one
sign and the magnitude of the third. The ratio is largest when the
same-sign eigenvalues coincide. It reduces to

    (8x^2+4xy+3y^2)/(8x^2-4xy+3y^2), x,y>=0,

whose maximum(8) occurs at y^2=8x^2/3. Same-sign eigenvalues give
ratio one. Consequently lambda q^2-p is a nonnegative functional
on every quadratic square and hence on the SOS cone. This is a
dual-cone assertion; no particular primal Gram for lambda q^2-p
is assumed.

Put N=||p||_B^2 and m=E_(S^2)p. Since <q^2,p>_B=5m and
||q^2||_B^2=5, pairing with p, and applying the result to its
complement and pairing with that complement, gives

    N<=5lambda m,
    N<=5(lambda-1)+5(2-lambda)m.                      (9)

These lines alone imply N<=(7+2sqrt(6))/2.

The [proved generic gradient estimate](POSITIVE_QUARTIC_COMPLEX_NORM_AND_MATRIX_BOUNDS.md)
also gives

    N<=(35/2)m-(25/2)m^2.                            (10)

For completeness, write p=m+H_2+H_4 on the sphere and put u=E H_2^2,
v=E H_4^2. The pointwise bound ||grad p||^2<=16p, the spherical
eigenvalues6 and20, and the Bombieri harmonic weights give

    16m^2+22u+36v<=16m,
    N=5m^2+(35/4)u+(315/8)v.

The ratio comparison (35/4)/22<=(315/8)/36=35/32 proves(10).
The parabola(10) and the second line of(9) intersect at

    m_0=2(lambda-1)/5  and  m=1.

The parabola increases through m_0, while that line decreases
afterwards. Therefore

    N<=(lambda-1)(9-2lambda)
      =(14+54sqrt(6))/25,                            (11)

proving(1). All squared-norm bounds scale by M^2 for a capM.

## 6. Scope

The exact support formula(7), its dual-cone consequence, the combined
bound(11), the binary bound(2), and the necessary jet bound(5) are
proved. They apply to real quartics with the stated positivity and cap.
There is no additional complex-supremum premise, by the earlier note.

The constant in(11) remains larger than both27/5 and16/3. This note
does not prove either sharper ternary estimate, a purity bound for a
gradient tensor, singularity of a canonical rank-three sextic
catalecticant, or an original-word selection theorem. The arithmetic
and optimizer obligations in the global lattice problem remain open.

Final saved-text review record: author, root, Socratic peer and as-of
auditor full publication-copy reviews PASS. No mathematical changes
were made after those reviews; only this review record was finalized.
