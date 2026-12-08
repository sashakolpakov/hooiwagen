# Acquiring every invariant harmonic-sector tensor bank

At logarithmic numerical degree and fixed original ring rank, every
support of real harmonic sectors can be tried within quasipolynomial
cost. The actual projected lattice, its kernel index and the optimal
positive Gram on that support are acquired from the input. A retained
nonconstant sector also has a polynomial-time original-direction and
literal-power readout. No hidden direction or integral decomposition
into sectors is assumed.

This extends the positive full-bank
[spherical MAXDET construction](SPHERICAL_MAXDET_GRAM_CORRECTION.md)
to its invariant singular projections. It also gives a precise limit:
on the free determinant-one norm-six family, every one of these
supports, with any positive Gram preserving its real-power diagonal,
still refuses the first approximate-shortest-output followed by an
original-power filter. This is a statement about that processor;
affine shell conditioning, changed arithmetic banks and input-dependent
or mixed-Galois supports are outside it.

The author, root, proof auditor and as-of auditor completed full
saved-text reviews: PASS. No mathematical program, source call,
experiment or historical replay was executed.

## 1. Rational harmonic projectors on the actual real-field module

Let n>=4 be dyadic, K=Q(zeta_(2n)), F=K^+, R=O_K and O=O_F.
Put m=[F:Q]=n/2. Let L be the actual projective R-module of fixed
rank r, with positive Hermitian form H recovered from its original
marked Gram. Restrict scalars to O, so the real-field rank is d=2r.
For a supplied totally positive h in F, let

    Q(x)=H(x,x)/h,       V=F L,
    Gamma=Gamma_O^k L,   N=binomial(d+k-1,k),              (1)

where k>=1 is numerical and Gamma denotes invariant tensors with
their inherited tensor metric. All tensor products in (1) are over O.
The coordinates of x^k in the orbit-sum basis are its ordinary
degree-k monomials; there is no division by k!.

Over F, the symmetric tensor space has its orthogonal harmonic
decomposition

    Gamma_F^k V = direct-sum_(j=0)^floor(k/2) W_j,
    W_j = I_Q^j Harm_(k-2j)(V),
    ell_j=k-2j,
    h_j=binomial(d+ell_j-1,ell_j)
                   -binomial(d+ell_j-3,ell_j-2).         (2)

The second binomial is zero when ell_j<2. Here Harm denotes the
kernel of metric contraction, and I_Q is symmetric insertion of
the inverse metric tensor. Thus the customary expression
q^j Harm_(k-2j) is interpreted in tensor coordinates using Q, not
by replacing the actual lattice with an ordinary polynomial basis.
Let P_j be the inherited-metric orthogonal projector onto W_j.

Contraction and insertion have exact matrices over F. Kernels,
images and orthogonal projection therefore acquire every P_j by
field linear algebra. All these matrices have polynomial written
height in n,k,N and the input length. No archimedean eigenbasis,
square root of Q or chosen original word is needed.

There are positive rational constants kappa_j, depending only on
d,k,j, such that at every real embedding

    ||P_j x^k||^2 = kappa_j Q(x)^k,
    sum_j kappa_j=1.                                     (3)

Indeed O(Q) acts transitively on the unit sphere, and the projector
is equivariant. A nonzero sector cannot vanish on every power,
since real powers span the symmetric tensor space; hence kappa_j>0.
One acquires the constants exactly by setting Q=I and x=e_1 in
the rational projector calculation. Orthogonality gives the sum.
Scaling Q by h does not change the projector subspaces or matrices.

For each nonempty subset A of the indices in (2), put

    P_A=sum_(j in A)P_j,       H_A=sum_(j in A)h_j,
    Lambda_A=P_A Gamma,        K_A=Gamma intersect ker P_A. (4)

The rational image in (4) is an actual O-lattice in its F-span.
Compute it from the original integer generators by integer normal
forms. Compute K_A by the original-coordinate kernel, rather than
replacing Lambda_A by a formal direct sum of integral sector pieces.
Both modules are projective. In particular, sector coupling and
projection denominators are retained.

## 2. The best positive Gram on each selected support

Use the inherited metric as reference on W_A. Among all positive
definite real or Hermitian Grams G on W_A satisfying

    ||P_A x^k||_G^2=Q(x)^k  for every real x,              (5)

the unique maximum-determinant one is

    G_A^*|_(W_j)=lambda_j times the inherited metric,
    lambda_j=h_j/(H_A kappa_j),       j in A.              (6)

To prove this, average G over the compact group O(Q). This preserves
(5), and concavity of log det cannot decrease its determinant.
The real harmonic representations in (2) are pairwise nonisomorphic
and have scalar commutants after complexification, including the
two-dimensional nonconstant representations of O(2). Thus the
average has one scalar weight per retained sector. Its diagonal
condition is sum_j lambda_j kappa_j=1. Maximizing
sum_j h_j log lambda_j under that condition gives (6).
Strict concavity gives uniqueness also among the original Grams,
not only among the invariant ones. Positive semidefinite alternatives
have zero determinant unless positive definite on the selected space.

The weights are rational and already acquired in (3). The full
support recovers the earlier inverse-sphere-moment MAXDET Gram.
For a proper support this is a genuine singular correction on the
ambient degree-k bank, but a positive metric on Lambda_A itself.

The exact ordinary determinant can be computed without any assumed
arithmetic splitting. Let G_Gamma be the inherited normalized-trace
Gram over O and G_(K_A) its restriction to the saturated kernel.
Orthogonal projection supplies the quotient metric, so

    det G_(Lambda_A,G_A^*)
       = det G_Gamma / det G_(K_A)
                         times product_(j in A) lambda_j^(m h_j). (7)

For a zero kernel its determinant is one. Formula (7) uses actual
integer bases and therefore includes every projection index.
Extend the resulting O-module and F-metric to R. With

    delta_F=det Gram(O,Tr_F/m)=2^(m-1),

the final ordinary determinant is

    det G_(R tensor_O Lambda_A)
          = (det G_(Lambda_A,G_A^*)/delta_F^(H_A))^2.      (8)

This is the same real-order normalization as in the full-bank note,
now with the selected rank H_A. The scalar zeta marks the extension
as an isometry; it is not the diagonal action zeta^k on all legs.
For an original word, (5) gives exactly

    q_A(P_A x^k)=average_sigma (H(x,x)_sigma/h_sigma)^k.   (9)

## 3. Every nonconstant sector has a priced direction inverse

First suppose d>2. Write P_harm,ell for top harmonic projection
in degree ell>=1. For a real unit vector x set

    T=P_harm,ell x^ell,
    kappa_ell=(d-2)_ell/[2^ell (d/2-1)_ell],              (10)

where (a)_ell is the rising factorial. This is the usual normalized
Gegenbauer projection identity. It also follows recursively by
orthogonal contraction and radial insertion. At ell=0 put kappa_0=1.

Self-contract T with itself over ell-1 slots using Q, and use Q on
the remaining second slot to obtain the self-adjoint endomorphism A_T.
Its trace is ||T||^2=kappa_ell. The stabilizer of x makes its axial
and perpendicular eigenvalues a,b constant on the two summands.
Contraction of T with x is harmonic and fixed by that stabilizer,
so it equals (kappa_ell/kappa_(ell-1)) P_harm,ell-1 x^(ell-1).
Consequently

    a=kappa_ell^2/kappa_(ell-1),
    a/kappa_ell=(d+ell-3)/(d+2ell-4),
    b=(kappa_ell-a)/(d-1).

It follows that

    B_T=A_T-beta_ell tr(A_T) Id,
    beta_ell=(ell-1)/[(d-1)(d+2ell-4)]                    (11)

has rank one, with image Fx. Its nonzero coefficient on that line is

    kappa_ell (d-2)(d+ell-2)
                       /[(d-1)(d+2ell-4)] >0.

For a nonunit x and a nonzero scalar multiple of T, homogeneity
multiplies A_T and B_T by the same nonzero scalar. Thus (11) still
recovers the direction. All contractions and rank checks are exact
over F. For d=4, beta_ell=(ell-1)/(6ell).

This works on ANY retained nonconstant sector. The insertion map
I_Q^j on Harm_ell has an acquired F-linear left inverse on W_j.
Applied to P_j x^k, it gives a fixed nonzero rational multiple of
Q(x)^j P_harm,ell x^ell. The scalar is irrelevant to (11).
No top-degree sector needs to be present in A.

For a supplied nonzero candidate z in the R-extended bank, first
require that it lies in the underlying F-span if literal original
real powers are requested. If A contains a nonconstant sector but
all those components of z are zero, reject: an actual nonzero real
power has positive norm in every such component by (3). Otherwise
use one nonzero component, undo insertion, form (11), and require
rank one. Take a nonzero column as an F-direction u. Check that
the ENTIRE candidate satisfies

    z=c P_A u^k.

If this holds, factor Z^k-c over F, test all F-roots t, and check
x=t u in the original integer lattice and metric. False candidates
are allowed to fail at any step. Every actual original power passes.

When d=2, a nonconstant harmonic sector has dimension two. Diagonalize
Q over F and split its two null directions over a quadratic extension.
In that basis its two harmonic coordinates are nonzero common scalar
multiples of z_+^ell and z_-^ell. Their ratio gives a degree-ell
equation for z_+/z_-, hence at most ell projective candidates over
that extension. Keep only F-directions, then use the same scalar
kth-root and original-lattice checks. This also has polynomial cost
in the numerical degree and written field data.

A purely radial support, possible only for even k, is different.
Its feature is a scalar multiple of Q(x)^(k/2), with a positive-
dimensional fiber. The construction does not provide a priced
original-word inverse in that case; original profile realization
remains necessary. The all-support determinant statement below
does not assume that this radial realization problem has been solved.

## 4. Acquisition and the finite support schedule

The original integer generators give a split surjection from a free
O-module to L. Applying invariant powers to a section shows that
the corresponding source orbit sums generate the ACTUAL Gamma in
(1). The existing
[divided-power module supplier](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md)
acquires all layers through k by coefficient dynamic programming and
integer normal forms. This includes nonfree source modules, with total
feature dimension binomial(d+k,k). No principal-basis promise is used.

All projectors, projected images, kernel lattices, sector weights,
Grams and inverse contractions above have polynomial written-bit
cost in n,k,binomial(d+k,k) and the original input length beta, at
fixed d. Exact rational linear algebra bounds their output heights
by a polynomial in the same quantities with a fixed exponent on beta.
Number-field factoring in the inverse has numerical degree at most k;
its false roots and original-lattice checks are charged as well.

There are

    2^(floor(k/2)+1)-1                                   (12)

nonempty supports. For k=O(log(2n)) this is polynomial in n, while
N and every H_A are polylogarithmic at fixed r. Trying every support
therefore has QP(n)*beta^C cost for an absolute exponent C, including
any published marked approximation calls at rank H_A. Clear rational
Gram denominators for such calls and undo that scalar afterward.
Their actual failure/verification convention remains the one recorded
in [the source boundary](../../PUBLISHED_BOUNDARY.md).

For a supplied profile with average(h)<=B and original integral Gram,
a verified original power of energy E<=A_k^2, where A_k=11nH_A,
gives a word through B whenever

    B^k n A_k^2 < (B+1)^k.                               (13)

This is the same embeddingwise positivity argument as in the
full-bank note, applied to (9). A single degree schedule valid for
every support may replace H_A by N in (13). At fixed r,B its first
successful k is O(log(2n)). Every true-profile word supplies a
norm-one feature in every support. These statements do not guarantee
that any source output is such a feature.

## 5. A matrix model that retains the harmonic-image index

For the rest of the note let r=2, d=4, and assume L is free with a
unit-volume Hermitian chart det H=1. This holds on the constant-profile
norm-six graph family under consideration. It is not inferred merely
from the absolute norm of an arbitrary determinant unit. The general
supplier in Sections 1--4 does not need this extra chart hypothesis.

In such a chart choose the usual alternating matrix J_2 and put

    T x=H^(-1) J_2 conjugate(x),       M_x=[x,T x].

Up to the immaterial sign choice for J_2, T is integral, anti-unitary,
and has square -Id. The columns are orthogonal, so

    M_x^* H M_x=H(x,x) Id.

In the Euclidean chart this is the usual quaternion matrix
[[z_1,-conjugate(z_2)],[z_2,conjugate(z_1)]]. Its squared
Frobenius norm is 2Q_0(x), where Q_0(x)=H(x,x).

For ell=k-2j define the polynomial matrix

    Psi_j(M)=det(M)^j Gamma^ell(M),
    h_j=(ell+1)^2,
    f_j=binomial(k,j)-binomial(k,j-1),                    (14)

with binomial(k,-1)=0. Use the inherited invariant-power metrics on
the source and target of Gamma^ell(M). Give Psi_j's matrix space
the Hilbert--Schmidt metric divided by ell+1 and by h^k. Then
Psi_j(M_x) has squared norm (H(x,x)/h)^k.

The matrix spaces in (14) are exactly the harmonic sectors after
complexification. Here is also the normalization needed for the
determinant bound. Under the isometry

    (Mat_2(C))^tensor k = End((C^2)^tensor k),

the invariant tensors are the commutant of the permutation action.
Schur--Weyl decomposition gives

    (C^2)^tensor k
       = direct-sum_j (det^j Sym^ell(C^2)) tensor C^(f_j).

The commutant block is End(det^j Sym^ell(C^2)) tensor Id_(f_j).
Its inherited squared Hilbert--Schmidt norm is f_j times the block
norm. Consequently the coefficient map Psi_j, with output norm
HS/(ell+1), has squared operator norm

    1/[f_j(ell+1)].

Applying this decomposition to Id_2^tensor k gives

    kappa_j=f_j(ell+1)/2^k.                              (15)

These weights sum to one. This proves the metric constants, rather
than assuming an integral splitting into Schur modules. Standard
duality and the two-row multiplicity formula are recorded in
[Goodman, Lectures 3--5](https://sites.math.rutgers.edu/~goodman/pub/webnuslect.pdf);
the metric multiplicity factor f_j is explicit above.

On a support A, put theta_j=h_j/H_A. The direct sum of the maps
Psi_j, with output block norm theta_j HS/(ell+1), is isometric
on real powers to the optimum (6). Its squared operator norm from
the inherited degree-k matrix tensor space is at most

    max_(j in A) (ell+1)/(H_A f_j) <= (k+1)/H_A.          (16)

Let W_0 be the R-module generated by the coefficient columns of
this direct-sum polynomial map in FOUR INDEPENDENT generic matrix
entries. Their entries are integral. They have full field rank H_A
by the decomposition above. Couplings between different sectors
are kept in this one coefficient-image module.

For the standard matrix metric, the domain orbit-sum Gram has
diagonal entries k!/alpha!, each at most 4^k. Thus (16) bounds the
squared norm of the coefficient map from ordinary Euclidean
coefficient coordinates by 4^k(k+1)/H_A. Any H_A independent
integer coefficient columns consequently have squared volume at
most [4^k(k+1)/H_A]^(H_A). Their span is a sublattice of W_0, so
the actual image lattice has no larger covolume.

For the written chart H, this determinant comparison transfers
without a bound on its condition number. The determinant of each
matrix-block metric, relative to H=Id, is a power of det H and
therefore one. The coefficient module W_0 is the same universal
integral image in that chart. We do NOT assert that the inherited
domain Gram in an arbitrary input basis is bounded by 4^k Id.
After the profile factor h^(-k), the squared ordinary determinant
scale obeys

    Delta(W_0) <= 4^k(k+1)/(H_A GM(h)^k).                 (17)

The actual real-field module has a further integral-coordinate
constraint. Set eta=zeta-conjugate(zeta), with |Norm_(K/Q)eta|=4.
For each coordinate, complexification of R=O+zeta O is the map

    (u,v) -> (u+zeta v, u+conjugate(zeta)v).

It has entries in R and inverse with denominator eta. The subsequent
change (x,conjugate(x))->M_x is integral and unimodular because H
is integral unimodular. Hence its image contains eta R^4 and is
contained in R^4. Taking degree-k invariant powers and then the
coefficient map proves

    eta^k W_0 subset W_actual subset W_0,
    [W_0:W_actual] <= 4^(k H_A).                          (18)

Here W_actual is precisely the R-extension of the projected actual
module in (4), in the matrix-feature coordinates. Equality of the
modules follows by linearizing their polynomial feature maps; no
surjectivity of an unsaturated formal sector lattice is assumed.
The isometry to (6) was established in (15)--(16). Therefore

    Delta(W_actual,G_A^*)
       <= 2^(4k/n) 4^k(k+1)/(H_A GM(h)^k).               (19)

This is an upper bound, sufficient below. Formula (7) remains the
exact acquired determinant. In particular (18)--(19) charge the
real-order/projection index rather than silently dropping it.

## 6. Every invariant support still refuses the first-output filter

Use the saved free even unimodular norm-six family with determinant
chart one, whose original minimum is six and whose minimum words
have constant Hermitian profile six. Its existence and shell
description are imported from
[the norm-six neighbor construction](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md),
not from a new sample or experiment. Assume dyadic n>=128.

Fix any nonempty support A, any supplied positive profile h with
average(h)<=6, and ANY positive definite local Gram on its actual
projected module preserving the power diagonal (9). The MAXDET
argument bounds its determinant by (19). Put H_*=H_A and
A_k=11nH_*. Choose k satisfying

    n A_k^2 < (7/6)^k.                                   (20)

The exact-cap processor retains an original-word feature only when
its tensor energy E is at most A_k^2, as required in (13).
Suppose a valid first approximate-shortest output passed this test
and were a literal original-word feature P_A x^k. Original verification
and (13) give q_L(x)<=6, so q_L(x)=6 and H(x,x)=6 at every
embedding on this family. Thus

    E=average_sigma (6/h_sigma)^k >= 1,
    GM(h)^k >= 6^k/A_k^2,                                (21)

the second inequality following from E<=A_k^2 and AM--GM.

Hermite's elementary bound uses ORDINARY dimension nH_*.
The first-output guarantee and (19) consequently give

    E <= A_k^2 nH_* Delta(W_actual)
      <= A_k^4 n(k+1) 2^(4k/n) (4/6)^k
      < (k+1)/n [(49/54)2^(4/n)]^k.                     (22)

For n>=128 the bracket is less than 15/16. One exact comparison
is 2^(1/32)<405/392, since (1+13/392)^32>1+32(13/392)>2;
multiplication by 49/54 gives 15/16. Also

    (k+1)(15/16)^k < 16,

because the geometric sum through k exceeds its last term
multiplied by k+1 and is less than 16. Equation (22) therefore
gives E<16/n<1, contradicting (21).

The conclusion holds for EVERY nonempty invariant harmonic support,
including the full support, the top sector, mixed supports, and
the radial-only sector. It holds for every valid first output and
every profile branch satisfying (20), so repetitions of that same
processor do not remove the refusal. For a radial-only support
this is an implication about any putative original-word feature;
it does not use an unavailable inverse solver.

The theorem does not address later linear combinations, singular
supports selected using input-specific directions, new arithmetic
modules, cross-embedding or mixed-Galois banks, or affine shell
conditions such as rho=1. In particular, fixing an affine radial
coordinate excludes the small homogeneous outputs and changes
the optimization problem; it is not covered by (22).

## Prior scope and review

Harmonic decomposition, Gegenbauer kernels, Schur--Weyl duality and
the contraction identities are classical. The repository already
uses spherical forms in [mixed-form descent](../../MIXED_FORM_DESCENT.md)
and harmonic kernels in the
[rotational-shell audit](ROTATIONAL_SHELL_KERNEL_LIMIT.md).
The full positive correction, nonfree divided-power acquisition and
real-order normalization are in the
[spherical MAXDET note](SPHERICAL_MAXDET_GRAM_CORRECTION.md).
The present composition prices all invariant sector choices, keeps
the actual image index, supplies a nonconstant-sector inverse, and
tests this entire singular family on the first-output processor.
It is not an impossibility theorem for tensor or sparse-subset methods,
and does not establish the global unconditional QP exact-SVP goal.

The author, root, proof auditor and as-of auditor completed full
saved-text reviews: PASS, with no mathematical corrections requested.
Only this new analytic note was edited. No mathematical execution,
source import, fixture or historical replay was performed.
