# Primitive unary orbits have a degree-four moment readout

**Status:** proved analytic continuation; author, root, proof auditor and
as-of auditor completed full final saved-copy reviews, including Section 5a:
PASS. No mathematical program, experiment,
import, build, producer or replay was executed.

One exact fourth moment of a target orbit supplies an integral quadratic
feature lattice on which the orbit is orthonormal. This gives an ordinary
norm-one readout in rank n, retaining the original unary ideal. The key
arithmetic fact is that the squared orbit spans a primitive sublattice
for n>=8. Acquiring that moment, or its rational span, remains open.

The same quadratic whitening is not integral on the full feature lattice.
We give a precise denominator obstruction, including its restriction to
pure squares, and distinguish it from combined profile and Veronese
corrections. Those combined corrections and higher-degree constructions
are not ruled out in general. Section 5a gives a specific obstruction
to one low-degree metric handling every target orbit at once.

Use the acquired unitary unary input from
[primitive split unary readout](PRIMITIVE_SPLIT_UNARY_READOUT.md):

    K=Q(xi), R=O_K, [K:Q]=n, xi of order 2n,
    alpha J bar(J)=R,
    q(x)=av_K(alpha x bar(x)),
    h=4-epsilon(xi+xi^(-1)), epsilon=+/-1.             (1)

Here n is dyadic and at least eight, J is the actual fractional ideal,
and no principalization or target word is supplied. Let G be the original
integral unimodular ordinary Gram, and P the integral matrix of xi on J.
The primitive exponent in the source target is absorbed into xi. All
lattice coordinates below refer to an acquired original integer basis.

## 1. The acquired second moment is an integral factorization problem

Suppose for the proof that w in J has alpha w bar(w)=h. The coefficient
basis 1,xi,...,xi^(n-1) is orthonormal for q_0. Multiplication by w into
(J,q) has adjoint x -> alpha bar(w)x. Thus v_j=xi^j w satisfies

    sum_j <v_j,x> v_j=h x.                            (2)

The signed orbit has unnormalized operator 2M_h and uniform average
M_h/n. Let U have the n unsigned orbit columns and S be the signed
coefficient shift, with S^n=-I. Then

    U U^T=M_h G^(-1)=:B,
    U^T G U=4I-epsilon(S+S^T),
    P U=U S.                                         (3)

The acquired matrix M_h=4I-epsilon(P+P^(-1)) is self-adjoint. Therefore
B is positive, symmetric and integral, because G is unimodular. Also

    det(B)=Norm_K(h)=A^2,
    A=(2+sqrt(3))^(n/2)+(2-sqrt(3))^(n/2),
    |det(U)|=A.                                      (4)

Conversely, an integer factor U with U U^T=B and P U=U S supplies
a target word: the intertwining identifies its columns with xi^j w,
and (2) identifies alpha w bar(w) with h. This is an exact acquired
integer factorization problem with a specified cyclic action; it is
not itself an algorithm for finding U.

The direct rational metric G'=G M_h^(-1) makes these columns
orthonormal, but det(G')=A^(-2)<1, while (G')^(-1)=B is integral.
Thus G' cannot be an integral positive Gram on the original J.
Dual integrality alone does not invoke the ordinary norm-one interface.

## 2. The actual quadratic feature lattice and exact whitening

Use the tensor-invariant, or divided-square, lattice

    Lambda=Gamma_Z^2(J)=span_Z{x tensor x:x in J}.

For an original basis e_i its basis consists of e_i tensor e_i and
e_i tensor e_j+e_j tensor e_i for i<j. The latter are ORBIT SUMS;
this is not the usual symmetric-quotient basis. In these coordinates
the pure-square feature has entries x_i^2 and x_i x_j. Put

    N=n(n+1)/2, T=P tensor P on Lambda,
    F=16I+T+T^(-1), f=F^(-1),
    u_j=v_j tensor v_j, 0<=j<n.                       (5)

The inherited tensor metric is positive and integral, with determinant
2^(n(n-1)/2), since det(G)=1. The operator T is orthogonal and has
order n, so F is positive with spectrum in [14,18]. Moreover

    <u_i,u_j>=<v_i,v_j>^2,
    Gram(u_0,...,u_(n-1))=16I+S_cyc+S_cyc^(-1).       (6)

The boundary signs and epsilon disappear on squaring. The u_j are
linearly independent because (6) is positive. Their span W is
T-invariant, T acts by the ordinary cyclic shift, and the new metric

    <y,z>_f=<y,f z>

makes this particular orbit orthonormal. What remains to check is the
actual lattice inside W; rational orthonormality alone would not suffice.

## 3. The squared orbit is primitive in the actual feature lattice

For n>=8,

    Lambda intersection W = sum_(j=0)^(n-1) Z u_j.    (7)

We prove independence of the orbit columns modulo every rational prime.
This is equivalent to the index of their span in its saturation being one.

At an odd prime p, the algebra R tensor Z_p is etale over Z_p, since
the cyclotomic field is ramified only at two. Trivialize J over this
product of local rings. The unitary identity in (1) makes the resulting
metric coefficient a unit. Over an algebraic closure of F_p, multiplication
by xi has its n distinct weights r, the odd residues modulo 2n.
Writing z_r for the coordinates of w in this trivialization, the profile
identity has the form

    h_r=unit_r z_r z_(-r).

The expression 4-epsilon(X+X^(-1)) vanishes at at most two roots X.
Consequently at most two coordinates z_r vanish. This conclusion also
holds if the quadratic has a repeated root; only the number of distinct
zero coordinates matters.

The T-weight indexed by a sum r+s modulo 2n has at least n/2 unordered
pairs {r,s}. Indeed it has n ordered pairs; there are either zero or two
diagonal pairs, so its unordered count is n/2 or n/2+1. For a fixed sum,
each zero coordinate kills at most one unordered pair. Since n/2>=4,
at least one nonzero pair remains in every T-weight. The projection of
u_0 to each of the n T-weights is therefore nonzero. The cyclic Fourier
matrix is invertible at p, and u_0,T u_0,...,T^(n-1)u_0 are independent.
This argument uses the actual J trivialization; no coefficient axis in
the original lattice has been acquired or assumed.

At two, complete at the unique prime pi=1-xi and choose a generator
of the local ideal J. The unitary identity gives a unit metric coefficient.
Since v_pi(h)=2 and conjugation fixes pi, the coordinate of w has
valuation one. It is pi times a local unit. Multiplication by the inverse
of that unit is an integral local automorphism, commuting with xi, and
its induced divided-square map preserves rank modulo two. We may thus
test the orbit of pi=1-xi in the coefficient basis of R tensor Z_2.

Modulo two, xi^j pi has coordinates e_j+e_(j+1), with the cyclic boundary
sign disappearing. Its square has coefficient one at the mixed orbit-sum
coordinate indexed by the edge {j,j+1}. These n cyclic edges are distinct.
No other squared orbit column contains that edge coordinate. Hence the
n columns are independent modulo two as well. This proves (7).

The n>=8 hypothesis is used in the odd-prime weight count. No claim for
n=4 is made by this proof. The local unit changes serve only to establish
primitivity and are not hidden acquisition steps in the algorithm below.

## 4. One fourth moment supplies the integral readout

Supply the unnormalized fourth moment of ONE unsigned orbit, equivalently
the quadratic-feature flattening

    M_4=sum_(j=0)^(n-1) u_j u_j^T.                    (8)

The signed orbit gives twice this matrix. Every entry is an ordinary
degree-four moment in the original coordinates. Its rational range is W.
Exact linear algebra and saturation/HNF acquire Lambda intersection W.
By (7) this is exactly the orbit lattice, not an unknown proper extension.
Restrict the acquired f-metric to this saturated lattice. Equations
(6)--(7) show that it is integral and isometric to Z^n, with unsigned
orthonormal basis u_0,...,u_(n-1).

Apply the
[ordinary integral norm-one interface](SCALAR_ENERGY_NORM_ONE_COVER.md#the-norm-one-solver-does-not-require-a-marking)
to this rank-n Gram. Its complete-output event returns precisely the
2n signed basis vectors in the valid supplied-moment case. Test both
signs for a pure-square tensor x tensor x in ORIGINAL integer coordinates,
then check x in J and alpha x bar(x)=h. The rank-one square test and its
integer square roots are exact polynomial work. It recovers an original
word, and the source unary/original-line readout can then be applied.

The weaker sufficient input is just the exact rational subspace W:
the moment (8) is one concrete way to supply it. No individual u_j or
word is needed for saturation, metric construction or the unit call.

All matrices have polynomial dimension, N=O(n^2), with O(n^4) moment
entries. Coordinate lengths of energy-four words are polynomial in the
original written input lengths, by positivity of the original rational
Gram and its inverse; summing n such products preserves that bound.
Saturation, rational matrix operations, integrality and positivity tests
have a fixed polynomial written-bit cost. The ordinary unit algorithm
adds its QP dependence on rank and retains its amplification/completeness
guarantee. A QP bank of bounded-height candidate fourth moments or
subspaces, guaranteed on a positive input to contain one correct W,
therefore suffices for search. For each candidate, require rank n and
T-invariance, perform the lattice and Gram checks, charge every unit
call, and verify every output in J.
Invalid candidates cannot create a false positive. No such bank is
acquired here.

This is a specialized reduction to fourth moments. The general
[integral feature compiler](DEGREE_TWO_FEATURE_INTEGRALITY.md#8-exact-shell-moments-do-supply-a-positive-integral-higher-degree-repair)
uses moments through degree 4k, hence degree sixteen at energy four.
Its cardinal-polynomial and moment-readout ancestry is
[CENTERED_DUAL_SHELL_RECOVERY](../../CENTERED_DUAL_SHELL_RECOVERY.md).
The special primitive orbit and its exact Gram permit the lower degree
here; they do not supply the missing moment itself.

## 5. Why the full-lattice whitening is not an integral repair

On all of Lambda, the determinant of the f-metric is at most

    2^(n(n-1)/2) 14^(-N)<1.                          (9)

It therefore cannot be an integral positive Gram. A local obstruction
also specifies which literal corrections fail. Work over Z_(7). The
inherited Gram is unimodular because its determinant is a power of two.
The self-adjoint Reynolds projector

    E_-=(1/n) sum_(j=0)^(n-1) (-1)^j T^j

is integral there. Its image W_-=ker(T+I) is an orthogonal unimodular
summand of rank n/2. In the embedding basis its pairs have r+s=n;
there are no diagonal pairs because 2r=n has no odd solution for n>=4.
On W_- the new metric is exactly 1/14 times the old one. Some integral
vector in this summand consequently has nonintegral new norm at seven.

The linearized quadratic profile map L on Lambda, defined by
L(x tensor x)=alpha x bar(x), is T-invariant. Thus L kills W_-.
Any literal Gram correction C^T A+A^T C built from these profile
constraints, including squares and their linear mixed multiples, leaves
the restricted form on W_- unchanged. The same statement applies after
adjoining constant and linear feature blocks and taking C=L-h times the
constant coordinate: a pure W_- vector has all those constraints zero.
For the actual affine degree-two integer feature lattice, the pure
quadratic intersection lies between 2 Lambda and Lambda: add the features
of x and -x and subtract twice the feature of zero. Its index is therefore
a power of two, so the obstruction at seven persists.

There is also a restriction on repairs that preserve the WHOLE quartic
diagonal p(x)=<x tensor x,f(x tensor x)>. Modulo seven, T is semisimple
because 7 does not divide n. The only eigenvalue at which F is singular
is -1: lambda+lambda^(-1)=-16=-2 implies (lambda+1)^2=0. On the
complement of W_- its inverse is integral at seven. Consequently

    7p(x) = (1/2)||E_-(x tensor x)||^2 modulo 7.       (10)

This is a nonzero quartic polynomial. To see that, over an algebraic
closure choose weights r,s,-r,-s with s=n-r and r odd. They are four
distinct weights. Normalize their nonzero opposite-weight pairings to
c_r,c_s. For x=a e_r+b e_s+c e_(-r)+d e_(-s), the only contributing
pairs are {r,s} and {-r,-s}. In the orbit-sum convention,

    ||E_-(x tensor x)||^2=4 c_r c_s a b c d.

The scalar is nonzero in characteristic seven. Thus the polynomial in
(10) is nonzero already over F_7, and, since its degree in every original
coordinate is at most four, it cannot vanish at every F_7 point. Lift a
nonzero point to an original integer x in J. Its p(x) has a genuine
denominator at seven. Hence no integral Gram can realize exactly this
quartic diagonal, even after adding arbitrary Veronese Gram identities.

These two obstructions MUST NOT be combined into a stronger claim.
Combined profile corrections AND Veronese identities can change the
diagonal away from the target variety and can change the Gram on the
non-pure tensor directions W_-. Indeed

    p(x)=sum_j c_j <x,P^j x>^2

for the acquired coefficients of f(T); it is a function of the profile
coefficients. It is one on the target-profile variety. Its denominator
residue therefore vanishes on that variety. The separate arguments above
do not exclude a combined correction, a changed acquired lattice, sparse
mixed features or higher degree. Section 4 gives a concrete positive
escape by acquiring the primitive orbit subspace first.

### 5a. Two target orbits prohibit an all-target low-degree unit repair

A separate obstruction concerns a metric required to make EVERY target
square a unit. If the same J contains two distinct root-of-unity orbits
of target words, there is no positive integral Gram on Gamma_Z^2(J)
with that requirement. This includes arbitrary combined profile and
Veronese corrections on that lattice.

Indeed distinct nonzero pure-square tensors cannot be negatives. In a
positive integral lattice, two norm-one vectors are either equal, opposite
or orthogonal: their integral pairing has absolute value at most one,
and equality forces proportionality. Consequently all distinct target
squares would form an orthonormal set. For any target word w, however,
the covariance identity (3) gives the SAME tensor

    sum_(j=0)^(n-1) (xi^j w) tensor (xi^j w)=B.       (10a)

Here the matrix B is interpreted as a symmetric tensor in the original
basis. Each orbit contributes n distinct squares. If two such sets
overlap, their root orbits already coincide. Otherwise their sums are
orthogonal under the proposed Gram, although both sums equal B and
have squared norm n. This is impossible.

The hypothesis occurs in an explicit input with n=8, J=R and alpha=1:

    w=1-xi^3-xi^5+xi^7,
    bar(w)=1-xi+xi^3+xi^5,
    w bar(w)=4-xi-xi^(-1).                           (10b)

The profile identity is the exact small-degree example in
[principal and dyadic restrictions](PRIMITIVE_UNARY_PRINCIPAL_AND_DYADIC_RESTRICTIONS.md).
Their coefficient supports modulo eight are {0,3,5,7} and {0,1,3,5}.
The cyclic gap lists (3,2,2,1) and (1,2,2,3) are not rotations, so the
supports are not translates. Hence the words are not related by a signed
power of xi, and the obstruction applies.

The same argument applies to the full affine feature of total degree
at most two or three, in its actual integer feature lattice. Use the
two SIGNED orbits: their zeroth moments agree, their odd moments vanish,
and their second moments agree by (3). Their feature sums are therefore
identical. The constant coordinate excludes opposite features, and the
linear coordinates distinguish all orbit words, giving the same
contradiction. Degree-four moments can distinguish these orbits.

This leaves the selected-orbit readout in Section 4 intact: it does not
demand unit length for the other orbit. Indeed the proved primitive
span of one supplied orbit has an integer complementary basis, so its
orthonormal metric has an integral positive extension once that span
and basis are supplied. Higher degree, smaller noninjective feature
maps, other acquired lattices, and corrections allowing output norm
greater than one lie outside this obstruction. The explicit example
is at n=8; no existence of two distinct target orbits for every n>=16
is asserted.

## 6. Resonant moments and the target-only reading radius

For embeddings indexed by odd r modulo 2n, write w_r=sigma_r(w).
The exact geometric sum gives, for even-degree tuples,

    sum_(j=0)^(n-1) product_l sigma_(r_l)(xi^j w)
      =n product_l w_(r_l), if sum_l r_l=0 modulo 2n;
      =0 otherwise.                                 (11)

At degree two only opposite weights survive, whose products are known
from h/alpha. Degree four has non-paired resonances such as w_1^3 w_(-3).
Magnitude relations do not determine those products for general compatible
complex phases; this statement does not assume that every such phase is
an integral point of J. The known covariance (3) is therefore not a
supplied fourth moment. The prior
[Fourier allocation relation list](FOURIER_ALLOCATION_RELATION_LIST.md)
already distinguishes fixed-profile tensors from word, phase and
input-class certificates; the latter remain constructive candidates.

Once any w is supplied, the integral readings y_j=<xi^j w,x> of another
target solution satisfy the sharper identity

    sum_j y_j^2=<h x,x>=av_K(h^2)=18.                (12)

Thus squared reading radius eighteen suffices for all target solutions,
followed by exact inversion, original membership and profile tests. The
source radius twenty-three remains the guarantee for the complete q<=4
ball. This sharpening does not acquire the initial word.

The positive result here is the primitive quadratic-orbit lattice and
its fourth-moment/subspace readout. Acquiring one valid moment or subspace,
or a combined integral profile correction with a priced input-derived
construction, remains the next operation. No uniform unary optimizer or
original minimum supplier is asserted.

Author, root, proof auditor and as-of auditor: full final repository-copy
reviews PASS, including (10a)--(10b) and the affine degree-three scope.
