# Positive quartic complex norms and two proved matrix bounds

This note proves that a nonnegative real quartic has the same supremum
on the real and complex unit spheres. In three variables, it then writes
the Bombieri norm of a sum of two quadratic squares as an exact
numerical-radius matrix objective. That objective has the sharp bound
32 for every traceless complex three-by-three matrix, and also for
every complex three-by-three matrix whose numerical range is a disk
centered at zero.
The corresponding squared Bombieri bound is 16/3.
For every nonnegative real quartic in d variables, a separate gradient
argument gives the uniform squared Bombieri bound d(d+4)^2/24 times
the squared sphere cap. In three variables this is 49/8.

The general ternary-quartic 16/3 bound remains unproved. Neither matrix
subcase covers all nonnegative quartics, and nonnegative ternary
quartics can require three quadratic squares. These results do not
prove vanishing for a canonical sextic piece of rank three, acquire a
minimum-bearing direction, or give a quasipolynomial optimizer.

**Review status.** The displayed derivations passed independent checks
before writing: the real/complex lemma and exact matrix objective by
the root, Socratic peer and proof auditor; the traceless estimate by
the root and proof auditor; and the centered-disk estimate by the root,
results auditor and proof auditor. The proof auditor independently
opened the primary disk-classification source. The complete saved note,
including the uniform gradient/Bombieri section and final summaries,
passed full review by the author, root, Socratic peer and results auditor.
No mathematical program, experiment, verifier, build or
historical replay was executed.

## 1. Real and complex suprema of a nonnegative quartic

Let p be a real homogeneous quartic in any finite number of variables,
nonnegative on real space. Define

    R(p)=max_(x real, ||x||=1) p(x),
    C(p)=max_(z complex, ||z||=1) |p(z)|.

Then

    C(p)=R(p).                                               (1)

We first prove this for a sum of two real quadratic squares. Write

    p(x)=(x^T A x)^2+(x^T B x)^2,
    Q=A+iB,

where A and B are real symmetric matrices. The numerical radius is

    w(Q)=max_(||z||=1) |z*Qz|.

For a complex unit vector z=u+iv, symmetry gives

    z*Qz=u^TQu+v^TQv.

This is a convex combination of real quadratic values after normalizing
the nonzero vectors u and v. Conversely real unit vectors are allowed.
It follows that

    w(Q)^2=R(p).                                            (2)

For any complex matrix Q and unit vectors x,y, set
`a=y*Qx` and `b=x*Qy`. The Hermitian support characterization of numerical
radius gives

    ||e^(i theta)Q+e^(-i theta)Q*|| <= 2w(Q).

The corresponding matrix element is
`e^(i theta)a+e^(-i theta)bar b`. Its maximum modulus over theta is
`|a|+|b|`. Therefore

    |a|+|b|<=2w(Q),       |ab|<=w(Q)^2.                     (3)

Take x=z and y=bar z. Since Q is symmetric,

    |ab|=|(z^TQz)(z^T bar Q z)|=|p(z)|.

Together with (2), this proves C(p)<=R(p) for two squares.

For a general nonnegative quartic and a given complex unit vector z,
restrict p to the real subspace spanned by Re z and Im z, using an
orthonormal real basis. That subspace has dimension at most two.
Every nonnegative real binary quartic is a sum of two quadratic
squares: in its homogeneous complex factorization, every real linear
factor has even multiplicity, and nonreal factors occur in conjugate
pairs. Splitting these factors gives p=q bar q with q a complex
quadratic, or the restricted form is identically zero. Writing the
real and imaginary parts of q gives the two squares. The preceding
argument bounds |p(z)| by the real supremum on that plane and hence
by R(p). The reverse inequality in (1) is immediate.

In particular, for a nonnegative real quartic, the condition

    0<=p(x)<=||x||^4 on real space

already implies `|p(z)|<=||z||^4` on complex space. An added complex
supremum condition does not narrow this quartic class.

The degree matters. In two variables the nonnegative sextic
`(x^2+y^2)^3-Re_formal((x+iy)^6)` has real circle supremum two,
but absolute value four at `(1,i)/sqrt(2)`. Here Re_formal means the
real-coefficient polynomial `((x+iy)^6+(x-iy)^6)/2`.

## 2. An exact two-square Bombieri objective

Now take three variables, put `q(x)=x^Tx`, and retain
`p=q_A^2+q_B^2`, `Q=A+iB` from section 1. For a homogeneous quartic
`p=sum_alpha p_alpha x^alpha`, use

    ||p||_B^2=sum_(|alpha|=4) |p_alpha|^2/binomial(4,alpha).

Complete tensor symmetrization gives

    <q_A^2,q_B^2>_B
       =((tr AB)^2+2tr(ABAB))/3.

Applying this also with A=B, and expanding Q, yields

    6||p||_B^2=F(Q),
    F(Q)=||Q||_F^4+|tr(Q^2)|^2+4||Q^2||_F^2.              (4)

For clarity, the identities used are

    ||Q||_F^2=tr(A^2+B^2),
    tr(Q^2)=tr(A^2-B^2)+2i tr(AB),
    ||Q^2||_F^2=tr(A^4+B^4+2ABAB).

One also has

    <q^2,p>_B=(|tr Q|^2+2||Q||_F^2)/3,
    ||q^2-p||_B^2=5+||p||_B^2
                     -2(|tr Q|^2+2||Q||_F^2)/3.          (5)

Equations (2) and (4) reduce the two-square 16/3 question to
`F(Q)<=32` when `w(Q)<=1`. The function F and numerical radius are
invariant under unitary similarity, so a matrix theorem may be proved
on a larger class than the initially complex-symmetric Q.
No bound for every complex three-by-three Q is asserted here.

## 3. The sharp bound for every traceless three-by-three matrix

For any complex three-by-three Q with `tr Q=0`,

    F(Q)<=32 w(Q)^4.                                      (6)

The zero matrix is immediate; otherwise normalize w(Q)=1. Write
`Q=A+iB` with A,B Hermitian traceless. Multiplication of Q by a unit
complex scalar rotates A,B and preserves w and F. Diagonalizing their
real two-by-two Hilbert–Schmidt Gram lets us assume

    tr(AB)=0.

Set

    a=tr(A^2), b=tr(B^2), c=tr(A^2B^2), t=a+b.

Each Hermitian support `Re(e^(i theta)Q)` is a contraction. In
particular A and B are contractions. Three real eigenvalues in [-1,1]
with sum zero have sum of squares at most two, so

    0<=a,b<=2,       0<=t<=4.

Both A^2 and B^2 are positive semidefinite. The same is true of
`I-A^2` and `I-B^2`; the trace of a product of two positive
semidefinite matrices is nonnegative. Consequently

    c>=max(0,a+b-3).                                      (7)

For every traceless three-by-three Hermitian H, its three eigenvalues
give the identity

    tr(H^4)=(tr(H^2))^2/2.

Compare the quadratic coefficient in this identity for `H=A+sB`.
Using `tr(AB)=0` yields

    4c+2tr(ABAB)=ab.

The matrix identities in section 2 remain valid for Hermitian A,B and
therefore give

    ||Q^2||_F^2=t^2/2-4c,
    F(Q)=4(a^2+b^2+ab-4c)=4(t^2-ab-4c).                  (8)

There are three elementary ranges:

* If `0<=t<=2`, the final bracket in (8) is at most `t^2<=4`.
* If `2<=t<=3`, the bounds a,b<=2 give `ab>=2(t-2)`. The
  bracket is at most `t^2-2t+4<=7`.
* If `3<=t<=4`, also use c>=t-3. The bracket is at most
  `t^2-6t+16<=8`.

This proves (6). Equality is attained by `sqrt(2)J_3`, where J_3
has ones in its two superdiagonal positions and zeros elsewhere:
its numerical radius is one, its Frobenius norm squared is four,
its square has Frobenius norm squared four, and tr(Q^2)=0.

For the quartic application, a real quadratic `x^T A x` is harmonic
exactly when tr(A)=0. Thus (2), (4) and (6) prove the sharp implication

    p=q_A^2+q_B^2, tr A=tr B=0, 0<=p<=q^2
        ==> ||p||_B^2<=16/3.                              (9)

Equality occurs already in this real symmetric class: let A have
entries one in positions xy and yx, and B have entries one in
positions xz and zx. Then

    p=4x^2(y^2+z^2),       ||p||_B^2=16/3.

So sharpness does not depend only on a nonsymmetric Jordan example.

## 4. The sharp bound for centered-disk numerical ranges

For every complex three-by-three matrix Q whose numerical range is a
disk centered at zero, the same inequality holds:

    F(Q)<=32 w(Q)^4.                                      (10)

This case can have nonzero trace. We use the disk classification of
A. S. Lewis and M. L. Overton, *Partial Smoothness of the Numerical
Radius at Matrices Whose Fields of Values Are Disks*, SIAM Journal
on Matrix Analysis and Applications 41 (2020), 1004–1032,
[Theorem 9.5 and Lemmas 9.6–9.7](https://cs.nyu.edu/~overton/papers/pdffiles/NumerRad.pdf).
Their footnote 4 credits an equivalent characterization to
Chien–Tam (1994), Theorem 2. The following calculation uses the
primary paper's stated classification, accounting for its factor-two
entry convention.

For nonzero Q normalize w(Q)=1. Up to unitary similarity it has the
form

    Q=[[0,a,b],[0,c,d],[0,0,0]].

Put `u=|a|^2+|d|^2` and `x=|b|^2`. In the case u>0 the
classification and its radius formula give

    c u=-ad bar b,       u+x=4.

Set

    alpha=|ad|^2/u^2<=1/4,
    |c|^2=alpha x.                                       (11)

The formulas needed for F are directly

    ||Q||_F^2=4+alpha x,
    |tr(Q^2)|^2=alpha^2 x^2,
    ||Q^2||_F^2=4alpha u+alpha^2 x^2.

Indeed the only possibly nonzero entries of Q^2 are ac,ad,c^2,cd.
Substitution yields

    F(Q)=16+64alpha-8alpha x+6alpha^2 x^2.

For fixed x in [0,4] this is increasing in alpha on [0,1/4], so

    F(Q)<=32-2x+3x^2/8<=32.                              (12)

The last quadratic is convex and has endpoint values 32 and 30.
Equality in this branch requires x=0 and alpha=1/4. Then b=c=0
and |a|=|d|=sqrt(2), giving sqrt(2)J_3 up to diagonal phases.

If u=0, the classification gives a=d=0, |b|=2, and |c|<=1.
Writing y=|c|^2, direct calculation gives

    F(Q)=16+8y+6y^2<=30.                                 (13)

This completes (10), including the degenerate disks. The zero disk
is the zero matrix and was excluded only to normalize the radius.
Combining (10) with (2) and (4) proves the 16/3 bound for every
two-square quartic whose associated Q has centered-disk numerical
range. No reduction of arbitrary matrices to disk matrices is used.

## 5. A uniform bound for every nonnegative quartic

Let p be a nonnegative real homogeneous quartic in d>=2 variables,
with real unit-sphere supremum M. If M=0 then p=0. Otherwise divide
by M temporarily, so that 0<=p<=1 on the sphere. We claim

    ||grad p(x)||^2<=16p(x)  for every real unit x.        (14)

Fix a unit tangent vector v at x. Restrict p to the real plane spanned
by x and v. As in section 1, its binary factorization gives
p=q_A^2+q_B^2 and a symmetric matrix Q=A+iB with w(Q)<=1.
When p(x)>0, rotate the scalar phase of Q so that q_Q(x)=sqrt(p(x))
is real and positive. The real symmetric matrix H=Re Q is a
contraction. Consequently

    x^T Hx=sqrt(p(x)),
    (v^T Hx)^2<=||Hx||^2-(x^T Hx)^2<=1-p(x),
    dp(x)[v]=4sqrt(p(x)) v^T Hx.

Choosing v in the direction of the spherical gradient yields
`||grad_S p(x)||^2<=16p(x)(1-p(x))`. At a zero of p, its gradient
vanishes because p is nonnegative. Euler's identity supplies the
orthogonal radial component `4p(x)x`, proving (14). This argument
uses no special catalecticant representation.

Write the orthogonal spherical harmonic decomposition

    p(x)=m+H_2(x)+H_4(x)  on S^(d-1),
    u=E[H_2^2],  v=E[H_4^2],  m=E[p].                    (15)

Here H_j is homogeneous harmonic of degree j; the corresponding
homogeneous polynomial decomposition is `p=m q^2+qH_2+H_4`, where
q(x)=||x||^2. Spherical Laplacian eigenvalues and (14) give

    16m^2+(2d+16)u+(4d+24)v<=16m.                       (16)

The three summands are also Bombieri-orthogonal, and their norms give

    ||p||_B^2 = a_0 m^2+a_2 u+a_4 v,
    a_0=d(d+2)/3,
    a_2=d(d+2)(d+4)/12,
    a_4=d(d+2)(d+4)(d+6)/24.                            (17)

For completeness, a degree-j harmonic H satisfies
`E[H^2]=j! ||H||_B^2/[d(d+2)...(d+2j-2)]`.
Multiplication by q from degree two to degree four has Bombieri
adjoint `Delta/12`. Since `Delta(qH_2)=2(d+4)H_2`, this gives
`||qH_2||_B^2=(d+4)||H_2||_B^2/6`; direct expansion gives
`||q^2||_B^2=d(d+2)/3`. These establish (17).

The ratio `a_4/(4d+24)=d(d+2)(d+4)/96` is at least
`a_2/(2d+16)`. Applying (16), then maximizing over 0<=m<=1,
therefore gives

    ||p||_B^2
      <= d(d+2)[(d+4)m-(d+2)m^2]/6
      <= d(d+4)^2/24.                                  (18)

Restoring the cap M multiplies the right side by M^2. In particular,
every nonnegative ternary quartic satisfies
`||p||_B^2<=49M^2/8`. This improves the scope of the previously
special gradient calculation, but 49/8 is larger than 16/3 and does
not settle the sharper ternary bound.

## 6. Exact scope of the remaining cases

The first theorem removes a distinction between real and complex
suprema for nonnegative quartics. The uniform bound in section 5
still falls short of the desired 16/3. The two matrix theorems cover the
stated traceless and centered-disk cases. Subtracting a scalar matrix from Q changes
both the original quartic and its norm constraint, so centering is
not a free reduction. A scalar phase preserves the quartic but
cannot turn a nonzero trace into zero.

Even a proof of `F(Q)<=32w(Q)^4` for every complex three-by-three
Q would only settle the two-square quartic case directly. For
example,

    p=3(x^2y^2+x^2z^2+y^2z^2)

satisfies `0<=p<=q^2`, since

    q^2-p=((x^2-y^2)^2+(y^2-z^2)^2+(z^2-x^2)^2)/2.

Its real projective zero set is the three coordinate axes. Every
quadratic in an SOS representation must vanish on those axes, so it
lies in span{xy,xz,yz}. The Gram-to-quartic map on this space is
injective, and p has the positive-definite Gram 3I. Hence p cannot
be represented by fewer than three real quadratic squares. This
simple example suffices to prevent replacing the whole ternary
problem by the two-square matrix problem.

The [canonical sextic branch](SEXTIC_CANONICAL_ORTHOGONAL_PAIR.md)
proves vanishing and pair acquisition for first canonical rank one
or two. Its rank-three restriction is a nonnegative ternary quartic.
Nothing in this note proves that this restriction admits a harmonic
two-square representation, that its associated matrix is a disk
matrix, or that its Bombieri norm always meets 16/3. The actual
projective coefficient ideals and source acquisition costs also
remain part of any eventual arithmetic application.

These are exact analytic inequalities and reductions. They do not
make a source call, enumerate a polynomial value set, or supply a
new minimum algorithm. The sharper 16/3 ternary bound and the global
unconditional quasipolynomial exact-SVP objective remain open.

Saved-text review record: complete author, root, Socratic-peer and
results-auditor PASS, including section 5, the summary updates and
the final scope wording. No mathematical corrections remain.
