# Two quartic covariants read an ordinary bounded-energy ball

**Review status:** author, root, proof auditor and results auditor completed
full saved reviews of this repository copy through (11), all PASS. No mathematical
program, experiment, producer, verifier, import, build or replay was executed.

This composes the squarefree canonical dual quartic with two elementary
covariants and the existing measured-contraction coefficient supplier.
It does not acquire a second quadratic algebra, require a rational
cubic-resolvent root, or enumerate ideal allocations. It DOES retain a
measured contraction gate. It does not prove that every source passes
that gate or has this canonical rank.

## 1. Source, actual canonical line and a unitary orientation

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K. Let L be a FREE integral
selfdual Hermitian R-module of rank two, with H linear in its first
argument and original ordinary metric q(z)=av_K H(z,z).
The ordinary Gram and scalar marking are retained throughout.
Put V=K L and q_0(u)=av_K(u bar(u)), the coefficient squared norm on K.

Put Gamma=Gamma_R^4 L and a4=96^(1/5). Suppose its first canonical
piece S has R-rank four. Acquire its actual saturated dual annihilator

    C=(Gamma/S)^vee subset Sym^4(L^vee),
    delta_C=nd(C)^2<=1/a4.                            (1)

The already-proved [squarefree dual-quartic theorem](QUARTIC_RANK_FOUR_DUAL_ANNIHILATOR.md) says
every nonzero F in C_K is a squarefree binary quartic. No root needs
to be K-rational. Its exact coefficient convention is F(z)=F(z^4)
on invariant tensors; in an orthonormal binary chart the dual norm is

    ||F||^2=sum_(j=0)^4 |f_j|^2/binomial(4,j),
    F(X,Y)=sum_(j=0)^4 f_j X^(4-j)Y^j.

Let D_L=det_R L with its determinant metric. It is an integral unitary
Hermitian line, and the free-source assumption makes it principal.
The priced prescribed-generator algorithm obtains a generator omega
of D_L of Hermitian norm one. Existence follows equivalently by taking
any principal generator, whose norm is a totally positive real unit,
and using the dyadic positive-unit-square theorem. This is the same
determinant orientation interface used in the
[squared-norm-tag prior](NONSPLIT_SQUARED_NORM_TAG_READOUT.md).
It is not a principalization of C.

Choose a K-basis e1,e2 with e1 wedge e2=omega. It need not be an
integral R-basis; a rational basis and exact rescaling suffice.
In this basis det H=1. The
[determinant-twisted real-structure theorem](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
therefore supplies the ordinary antiunitary involution on C_K without
a residual determinant metric factor. Choose a nonzero fixed F by
Hilbert90: from F0 use F0+UF0 if nonzero, and otherwise iF0. All
operations are exact field linear algebra of polynomial written cost.

Write the ACTUAL integral line as C=A F, where A is an acquired
fractional R-ideal. It need not be principal. In unitary oriented
archimedean charts, U-reality gives

    f4=bar(f0), f3=-bar(f1), f2 real.

Set

    I=I_cl(F)=12 f0 f4-3 f1 f3+f2^2.

This invariant takes values intrinsically in D_L^(-4); omega trivializes
that line integrally and isometrically. Thus I belongs to K^+, and

    I=6||F||^2>0 at every embedding.                   (2)

The coefficient-integral invariant law C^2 -> D_L^(-4) proves that

    b=(I)A^2 is a nonzero integral R-ideal,
    Norm(b)^(1/n)=6 delta_C<=6/a4.                    (3)

The equality follows from
delta_C=Norm(A)^(2/n) product_tau ||F_tau||^(2/n).
Hence the coefficient-lattice root parameter
c_0=Norm(b)^(2/n) is at most(6/a4)^2. Neither a generator of A nor
an integral normalized quartic F has been assumed.

## 2. Two scalar tags with the SAME exact denominator bound

In the omega-oriented basis define the UNDIVIDED Hessian quartic

    J_F(X,Y)=F_XX F_YY-F_XY^2.

It has degree four in X,Y and degree two in the coefficients of F.
There is no division by3,12 or a polarization factorial. Intrinsically
the Hessian is valued in Sym^4(V^vee) tensor D_L^(-2); omega again
trivializes the determinant factor. A local integral basis differs
from omega by a local unit. Consequently coefficient integrality gives

    A F(z) subset R, A^2 J_F(z) subset R for z in L.

For each original word define

    s(z)=F(z)^2/I,       t(z)=J_F(z)/I.

Both are elements of K, and the actual ideal identities above imply

    s(z),t(z) in b^(-1).                              (4)

No assertion that the full tag image is all b^(-1) is needed. Listing
the containing ideal and filtering original words will be complete.

For an embedding put h=H(z,z). Cauchy--Schwarz for the symmetric
four-tensor gives |F(z)|<=||F|| h^2. For the Hessian, first take a unit
vector z=(1,0) in an orthonormal oriented chart. Direct differentiation
gives J_F(z)=24f0 f2-9f1^2. If S=||F||^2, then

    24|f0 f2|<=12sqrt(6)(|f0|^2+|f2|^2/6),
    9|f1|^2=36(|f1|^2/4).

Since 12sqrt(6)<36, the sum is at most36S. An SU(2) change of chart
takes any unit vector to this one while preserving the orientation,
Bombieri norm and Hessian covariance. Homogeneity gives
|J_F(z)|<=36||F||^2 h^2. Combining with(2) proves

    |s(z)|<=h^4/6,       q_0(s(z))<=av(h^8)/36,
    |t(z)|<=6h^2,        q_0(t(z))<=36av(h^4).          (5)

No Hessian coefficient was divided to obtain this bound. The tensor
norm and determinant metric factors are those of the original source.

## 3. A written uniform moment budget at ordinary energy six

For a nonzero integral word, h=H(z,z) is a totally positive integral
element of R, with av(h)=q(z) a positive integer. The existing
[positive-profile Fourier rigidity proof](COHEN_SPARSE_POSITIVE_PROFILES.md) gives, for av(h)<=k,

    sum |power-basis coefficients of h|<=B(k),

where B(k) is bounded independently of n for each fixed k. Therefore
house(h)<=B(k) and av(h^r)<=k B(k)^(r-1). In particular both moment
caps in(5) have an absolute bound at k=6. This uses no integral
spectral factor and no sum-of-Hermitian-squares assertion.

To obtain a WRITTEN bound without guessing the large Fourier-rigidity
constant, use the already-priced complete positive-profile bank in
[Fourier square recovery](../../FOURIER_SQUARE_RECOVERY.md), at mean bound6. Filter
its leaves by reality, total positivity and mean<=6. It contains every
such integral h, at cost2^{O(log^2(2n))} times a fixed polynomial in
written bits. Compute exactly

    R_6=max(1,ceil(max_h av(h^8)/36),
                  ceil(max_h 36av(h^4))).              (6)

The finite bank includes constant profiles, so the maximum is nonempty.
Its polynomial expressions have fixed degree and polynomial written
height. Fourier rigidity proves R_6 is an absolute constant uniformly
in n; no numerical calibration is claimed. The algorithm computes it.
It need not identify the profile of a particular unknown source word.

At other caps the same construction is valid with the explicit bank
cost2^{O(k^2 log^2(2n))} and its measured R_k. Cohen's dependence alone
does NOT give a polylogarithmic R_k when k grows polylogarithmically.
The ordinary-six conclusion below keeps the fixed cap explicit.

## 4. Every tag pair has at most32 original-space candidates

First F and J_F have no common geometric projective root. At a simple
root choose linear coordinates with the root(0:1) and
F=X(cY^3+...), c!=0. Then

    J_F(0,1)=-9c^2!=0.                               (7)

This also proves J_F is nonzero and not proportional to F. These
claims are in characteristic zero; they impose no residue assumption
at2 or3. In particular s=t=0 comes only from z=0.

For supplied s,t in K, seek

    F(z)^2=sI,       J_F(z)=tI.                        (8)

If t!=0, every nonzero solution lies on a zero of

    t^2 I F(X,Y)^2-s J_F(X,Y)^2.                       (9)

This degree-eight homogeneous polynomial is nonzero: if s=0 this
follows from F!=0; if s!=0 an identity would make J_F proportional
to F over an algebraic closure, contrary to(7). It has at most eight
K-rational projective zeros. Acquire all such lines by factoring the
one-variable chart polynomial and checking the vertical line. For a
written nonzero vector v on each line reject J_F(v)=0; otherwise solve

    lambda^4=tI/J_F(v)

over K, and verify both equations(8). There are at most four roots
per line, hence at most32 candidates. If s=0 only the at most four
F-zero lines are needed, so the stronger bound16 holds.

If t=0,s!=0, use the at most four J_F-zero lines. On each F(v)!=0 by
(7), and solve lambda^8=sI/F(v)^2. There are at most eight roots per
line, again at most32 candidates. Handle(0,0) by returning zero.

All degrees are at most eight. Exact number-field polynomial
factorization and rational chart construction have polynomial written
cost. This is a complete finite fibre, not a search over ideal
classes or arbitrary affine lattice lifts. Every resulting vector is
tested for ORIGINAL L membership and original q(z)<=6. These checks
remove every false pair and every nonphysical root.

## 5. Measured contraction acquires both complete tag lists

Use the existing [measured-contraction supplier](FRACTIONAL_SPLIT_PRODUCT_TAG_REDUCTION.md#7-a-measured-contraction-supplies-the-complete-tag-ball), with the changed energy budget below.
Use the standard K_m=Q(zeta_(2m)) for dyadic2<=m<=n. By exact lattice
intersection acquire b_m=b intersection R_m and N_m=Norm(b_m).
Supply a written rational C>=1 and test

    N_m^2<=C^m.                                      (10)

Then b_m R subset b, so

    b^(-1) subset b_m^(-1)R
       =direct_sum_(0<=j<n/m) zeta^j b_m^(-1).

Temporarily let B>=1 be a written coefficient-energy budget.
This sum is coefficient-orthogonal. Every nonzero base block has
q_(0,m)>=N_m^(-2/m)>=1/C, by the integral norm of(x)b_m and AM--GM.
Thus a coefficient-energy-B tag occupies at most floor(BC) blocks.

The quotient b_m^(-1)/R_m has N_m<=C^(m/2) elements. Enumerate its
Smith/HNF representatives and center each coefficient in[-1/2,1/2).
For L_B=ceil(sqrt(B)), every base point of energy<=B has its integer
correction in{-L_B,...,L_B}^m. There are at most

    M_B=N_m(2L_B+1)^m

base proposals. Test all energies exactly. Assemble nonzero base
points in at most floor(BC) distinct blocks, including zero, and
filter q_0<=B and ORIGINAL b^(-1) membership. The number of trials
is at most(1+(n/m)M_B)^floor(BC), including all failed cosets,
corrections, placements and membership tests.

Take B=R_6 from(6), and use the resulting single complete scalar
list for both s and t. Try every ordered pair and run Section4.
Squaring the list-size bound only changes the absolute constant in
the exponent. Apart from the already-charged canonical source, the
complete algorithm costs

    [2^{O(log^2(2n))}
      +exp(O(R_6 C[log(2n)+m log(2R_6 C)]))]
                    poly(original bits+bits(C,R_6),n). (11)

The first term acquires the explicit moment budget. All original-bit
exponents are fixed. The canonical source itself has its existing
QP cost; determinant prescribed generation and the remaining algebraic
steps have polynomial written cost. Any required randomized arithmetic
is verified and amplified over the charged call count. No norm-one
test is run separately for candidate cofactor allocations.

Height is also controlled. Norm(b) annihilates R/b, so every scalar
tag in b^(-1) has denominator dividing Norm(b); its power coefficients
are bounded by sqrt(R_6). Its written length is
O(n[1+log Norm(b)+log R_6]). The same observation for b_m controls
all base proposals. Field factors have bounded numerical degree and
polynomial written output height. Original chart denominators are
retained in the final membership tests.

Because R_6 is uniformly constant, polylogarithmic C,m make(11) QP.
If a moment budget is already supplied, fixed B,C and m=O(log n)
make the coefficient enumeration and finite-fibre readout polynomial;
the displayed full procedure still includes the QP moment-bank and
canonical-source acquisition costs. No original module, ideal class
or quadratic algebra is required to descend to K_m.

The root bound(3) ensures a terminal passing m=n at a constant C,
but does not ensure a small passing degree. The
[prime-weight companion](PRIME_WEIGHT_CONTRACTION_BOUND.md)
gives the additional sufficient criterion: with
M_b=product_(odd P|b)p(P)^(v_P(b)), there is a passing degree
O(min(n,1+log M_b)) and budget at most4 Norm(b)^(2/n). In particular
QP M_b supplies a QP branch. Bounded root alone is not that criterion.

## 6. Exact output and remaining scope

Every nonzero original word with q(z)<=6 has integral positive profile h,
tags in the enumerated balls by(4)--(6), and appears in its finite
fibre. Conversely every retained output passes original membership
and energy checks. The output is therefore the ENTIRE original
ordinary ball through6, including the separately handled zero. A nonzero output yields the
global minimum by selecting the least positive energy. If zero is the only
output, the correct conclusion is mu(L)>6, not that L has no word.

This branch covers rank-four canonical annihilators regardless of
whether their cubic resolvent is reducible. It uses neither an
individual quartic zero containing a minimum nor a second compatible
CM algebra. The squarefree canonical theorem and its slope bound are
essential inputs; no claim covers every canonical rank or every
contraction. Unbounded original minima and uniform passing-contraction
acquisition remain outside the theorem.

The scalar invariant, undivided Hessian and finite binary fibres are
classical elementary constructions. The existing
[symmetry-shell measurement theorem](../../SYMMETRY_SHELL_MEASUREMENTS.md)
already combines homogeneous banks with no common projective zero,
finite-fibre reconstruction and Fourier readings; it also gives
complete ball readout from one suitably short supplied anchor.
No novelty is claimed for that general finite-fibre principle.
The present composition uses
their ACTUAL canonical coefficient ideal, determinant normalization,
complete finite-fibre readout and the already-proved contraction
supplier. Existing bounded-field-root and profile-bank methods receive
credit; an h-only invariant is not claimed to choose an unknown word
without its two acquired value lists.

## Review record

The author, root, proof auditor and results auditor each completed a full
saved review of this repository version through (11), all PASS. The
mathematical text is frozen; no review corrections remain.
