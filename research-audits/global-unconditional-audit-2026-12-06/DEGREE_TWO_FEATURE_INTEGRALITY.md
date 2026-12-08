# Degree-two shell features: integrality and a quaternionic frame

The author, root, proof auditor and Socratic peer completed full saved-text
reviews of this repository copy with PASS, including section8 and its
subset-moment-bank refinement.
No mathematical program, import, experiment or replay was run.

## 1. Positive shell kernel, but a nonintegral full image

Let (L,b) be a positive integral lattice, V=L tensor Q, and let k>=2
be an integer. Use the FIXED rational feature map

    Phi(x)=(x tensor x,x) in Sym^2(V) direct-sum V,
    Lambda=span_Z{Phi(x):x in L}.

With inherited symmetric-tensor metric on the first block, give the
blocks weights 1/(2k^2) and 1/(2k). Its positive kernel is

    K(x,y)=(b(x,y)^2+k b(x,y))/(2k^2).             (1)

If +/-x_i form an orthogonal norm-k frame, their images are orthonormal.
This only concerns those shell images. For a primitive x in a unimodular
L, there is y in L with b(x,y)=1; hence K(x,y)=(k+1)/(2k^2) is not an
integer. In particular every minimum x has this problem. The full image
lattice is not integral. Intersecting it with its metric dual excludes
Phi(x), and scaling the Gram removes its unit norm.

Lambda is nevertheless acquired in polynomial written-bit work.
For a basis e_i, the values at e_i,-e_i,e_i+e_j generate it: write an
arbitrary integer word using the binomial identity in section4. HNF
and the rational Gram are explicit. Acquisition alone does not meet
the integral norm-one solver's hypothesis.

## 2. Arbitrary Gram corrections on this fixed map also have a limit

Suppose x_1,...,x_D span V, b(x_i,x_j)=k delta_ij, and a proposed
positive Gram on the feature space makes all 2D Phi(+/-x_i)
orthonormal. This Gram need NOT be (1), invariant, or block diagonal.
Their differences

    d_i=Phi(x_i)-Phi(-x_i)=(0,2x_i)

span the entire linear block and have Gram 2I. Consequently, for every
y,z in V, the FORCED pairing is

    <(0,2y),(0,2z)> = 2 b(y,z)/k.                  (2)

Both vectors in (2) belong to Lambda when y,z belong to L. Thus
integrality of the corrected Gram on Lambda requires

    k divides 2 content(b|L),                       (3)

where content is the gcd of the entries of an integral Gram.
For unimodular L this gcd is one, so (3) is impossible for k>2.
This applies to the genuine free even norm-six orthogonal-minimum-frame
family in [GLOBAL_NORM_SIX_FRAME_AUDIT](../sparse-prime-charts/GLOBAL_NORM_SIX_FRAME_AUDIT.md),
not only a continuous frame.

For a PROPER acquired line N=L intersect Kx, apply the same proof in
its rational span. A constant-profile-k word gives an ordinary
orthogonal frame through its scalar rotations. The necessary condition
is k divides 2 content(b|N). N need not be unimodular, so contradiction
is not automatic. No sufficiency is asserted. If N is actually acquired,
the existing unary profile-k processor already lists its relevant shell.
A promise that the unknown minima lie on one line does not acquire N.

## 3. Why adding only positive zero-lock blocks cannot repair (1)

If a positive-semidefinite Gram correction has zero quadratic value on
Phi(x), Cauchy--Schwarz makes its entire Phi(x) row zero. It therefore
cannot change the nonintegral pairing with Phi(y) in section1. This
includes adding feature blocks that vanish on the desired shell.
An effective correction must alter those mixed pairings, change the
image/submodule, or change the feature map; simply preserving the unit
diagonal by a positive add-on cannot do it.

Even an indefinite correction with positive final Gram cannot evade
section2 on the stated full frame. Higher odd features are outside that
argument: their signed differences are no longer a basis of the linear
block. Selecting a proper integral sublattice is also outside it.

## 4. A positive control and the role of divided coordinates

For the coefficient lattice with b=k times the standard dot product,
(1) is integral: K(x,y)=binom(x dot y+1,2). In fact Lambda has the
orthonormal basis Phi(+e_i),Phi(-e_i), and

    c_ij=Phi(e_i+e_j)-Phi(e_i)-Phi(e_j), i<j.

For integer coordinates x_i the exact identity is

    Phi(x)=sum_i binom(x_i+1,2) Phi(e_i)
           +sum_i binom(x_i,2) Phi(-e_i)
           +sum_(i<j) x_i x_j c_ij.                (4)

The mixed c_ij are extra unit directions, so readout must filter for
actual features. This example is already solved by scaling the original
integral Gram by k; it does not provide a hidden-frame algorithm.
Changing to binomial/divided-power coordinates is an invertible linear
change of the SAME feature map/image and transported Gram. It cannot
repair section2 by notation alone. Enlarging the polynomial span or
changing its final Gram is a different operation.

## 5. A positive profile word supplies a full quaternionic frame

Let L be free unimodular binary over the dyadic CM ring R. Acquire its
integral antiunitary T with T^2=-I. Use H linear in its first variable,
v*(x)=H(x,v), and write w=Tz for a word with H(z,z)=k. Then z,w are
orthogonal, both of profile k. The integral selfadjoint operators

    A=z w*+w z*, B=i(z w*-w z*), C=z z*-w w*

satisfy, in the ordered field basis (z,w),

    A=k[[0,1],[1,0]], B=k[[0,i],[-i,0]], C=k[[1,0],[0,-1]].
    A^2=B^2=C^2=k^2 I,
    AB=-ik C, BC=-ik A, CA=-ik B.                   (5)

Each anticommutes with T. Thus U=iA,V=iB,W=iC belong to the acquired
pure right-endomorphism lattice and

    U^2=V^2=W^2=-k^2 I,
    UV=kW, VW=kU, WU=kV; reversed products negate.  (6)

They are pairwise orthogonal for half-normalized Hilbert--Schmidt
metric, each of squared energy k^2. The entire pure quaternion space
therefore has an unknown F-rank-three orthogonal frame of this scale
whenever the original profile word exists. Its O_F-span is integral
and full, but its index can be exponential in field degree. For the
standard L=R^2 and z=2e_1, k=4, it is four times an integral unit pure
frame. The acquired pure order contains that unit frame, so the index
is at least 4^(3d), where d=[F:Q]. Neither the
frame nor an integral short probe is supplied by these identities.
The F-structure does not restore the lost K-marking. This is possible
structure for mixed frame tensors, not a new acquisition theorem.

## 6. Integer-valued radial interpolation does not solve positivity

The polynomial P_k(t)=binom(t+k,2k) has integer values on integers
and gives the identity kernel on ALL distinct norm-k lattice words.
For k>=2 its coefficient of t^(2k-2) is negative, since

    (2k)! P_k(t)=t(t+k) product_(j=1)^(k-1)(t^2-j^2).

On integer multiples a_i v of any fixed nonzero v, choose 2k+1 distinct
integers a_i. The kernel matrix P_k(b(v,v)a_i a_j) is a Vandermonde
congruence of the diagonal matrix of polynomial coefficients times
positive powers of b(v,v). Its negative coefficient makes that matrix
indefinite. Integer-valuedness has not supplied a positive feature Gram.
This is the even-degree counterpart of the existing rotational-kernel
audit, not a prohibition on nonradial or input-dependent constructions.

More generally a polynomial kernel p(b(x,y)) positive on ALL lattice
words must have nonnegative monomial coefficients, by the same finite
Vandermonde argument on integer multiples. If p(0)=0 and p(k)=1 with
k>1, then 0<p(1)<=1/k<1. On a unimodular L a pairing one occurs, so
the full kernel cannot also be integral. This last statement is only
about polynomial DOT-PRODUCT kernels on the full image. Features using
other input readings, shell-conditioned image lattices, higher odd
blocks with a different final Gram, and mixed tensor corrections remain
open.

## 7. What the existing higher-degree suppliers do provide

The exact integer-Newton construction acquires the full value lattice
and its integer-valued dual in a written polynomial span of degree t,
using binom(D+t,t) source evaluations. If D=poly(n) and t=polylog(n),
their number is n^{polylog(n)}. Thus higher odd features and all their
justified binomial divisions have quasipolynomial acquisition cost
in this regime, with a fixed original-bit exponent.
This is arithmetic acquisition, not integrality of their chosen Gram.

The inverse-sphere-moment MAXDET construction separately acquires a
positive rational Gram preserving a prescribed polynomial diagonal.
It does not make that Gram integral on the actual feature lattice.
The small-measurement joint processor also prices exact value modules,
sharp scalar gates and real image-integrality certificates; minimum
energy in the original integer fibers remains a separate operation.
None of these proved suppliers currently combines the needed unit-shell
normalization, integral positive Gram and complete original-word readout
for the unknown frame. This is a precise missing operation, not a claim
that no higher-degree correction can satisfy it.

## 8. Exact shell moments do supply a positive integral higher-degree repair

There is a constructive positive answer once a specific moment supplier
is provided. Let S={v in L:b(v,v)=k}, including both signs, and use the
FULL polynomial feature Psi of all monomials of degree at most2k in
an original integer basis. In particular it includes constant and
linear coordinates. Acquire the actual full-rank lattice

    Lambda=span_Z{Psi(x):x in L},
    N=binom(D+2k,2k),

by the existing integer-Newton construction. Work in its acquired
integer basis. For v in S, the cardinal polynomial

    P_v(x)=binom(b(v,x)+k,2k)                       (7)

is integer-valued on L, has degree at most2k and satisfies
P_v(w)=delta_vw for w in S. Indeed all shell pairings are integers
between -k and k, and equality at k forces v=w.
Write U for the unknown matrix whose columns are Psi(v), and E for
the unknown matrix whose rows are the linear functionals P_v on the
feature space. Both matrices are INTEGRAL in this lattice and its dual,
and

    EU=I,    M=UE,    R=E^T E.                    (8)

Thus the shell features span a primitive direct summand of Lambda.
Choose any acquired positive integral Gram H_0 on Lambda, for example
the identity in its integer basis. The Gram

    G=R+(I-M)^T H_0 (I-M)                         (9)

is positive definite and integral. For a nonzero feature-space vector
y, its quadratic value is ||Ey||^2+||(I-UE)y||_(H_0)^2; both terms
cannot vanish because their simultaneous vanishing gives y=UEy=0.
For shell columns, (I-M)U=0 and U^T R U=I. Therefore every Psi(v),
v in S, is an orthonormal unit vector for (9). Extra unit vectors
are allowed and will be filtered.

Importantly, constructing (9) does not require the individual shell
points once their exact moments are supplied. The two matrices are

    M=sum_(v in S) Psi(v) P_v,
    R=sum_(v in S) P_v^T P_v.                     (10)

Each coefficient of P_v is a polynomial in v of degree at most2k.
Hence every entry of (10) is obtained by contracting the input Gram
and the unnormalized shell moments of total degree at most4k,
including the zeroth moment |S|. Lattice-basis changes are acquired
exact rational linear algebra. This constructs M,R,G without first
listing S. When S is empty, M=R=0 and G=H_0, and the same final
feature test rejects all unit candidates.

Apply the [ordinary integral norm-one interface](SCALAR_ENERGY_NORM_ONE_COVER.md#the-norm-one-solver-does-not-require-a-marking)
to this acquired N-dimensional Gram. For each returned vector, test
both signs, undo the feature-basis change, require constant coordinate
one and integral linear coordinates x, then check all monomial
coordinates and b(x,x)=k. Every shell point is returned on the
norm-one algorithm's complete-output event. The exact tests reject
spurious units. Its ordinary-unit list has at most2N signed entries;
the algorithm's published completeness probability and amplification
are retained. No original cyclotomic marking is required here.

There are binom(D+4k,4k) supplied moments. Acquisition, contractions,
integrality/positivity checks and filtering have cost polynomial in
that quantity and the written input/moment lengths, with an absolute
original-bit exponent. The unit-vector call adds
2^{O(log^2(2N))} times a fixed polynomial in those written lengths.
At D=poly(n), k=polylog(n), and moment lengths bounded by a fixed
polynomial in the original bits and these dimensions, this is QP in n.
Actual shell-moment lengths meet that bound: the original positive
Gram bounds coordinate bit lengths, and (8) gives |S|<=N. A supplier
still has to compute the exact moments, not just promise their height.

For decision or finding ONE word, the supplier can be weaker. Replace S
throughout by any nonempty subset T of the norm-k shell and supply its
unweighted moments through degree4k. The same cardinal identity EU=I,
integral Gram and readout recover every selected feature, and therefore
at least one original norm-k word. Extra accepted shell words are
harmless. A QP-size bank of bounded-height moment arrays guaranteed,
on a positive query, to include those of one such nonempty T consequently
suffices for decision/search: construct each candidate Gram, reject
nonintegral or nonpositive candidates, and run the verified unit-vector
readout on the rest. All calls and failed branches are charged. Arbitrary
other arrays cannot cause a false positive because every returned word
is checked in the original lattice. Completeness retains the amplified
unit-vector success probability. Complete SHELL output still uses S;
no QP acquisition of this weaker subset-moment bank is asserted.

The cardinal polynomials and moment-based shell reconstruction are
already in [CENTERED_DUAL_SHELL_RECOVERY](../../CENTERED_DUAL_SHELL_RECOVERY.md).
That note gives a different complete readout using multiplication
matrices when the requisite moments are available. Here the additional
output is an explicit positive INTEGRAL unit-shell Gram and a primitive
direct-summand certificate. No degree-saving is claimed: on the full
signed shell all odd moments vanish anyway. This construction shows
that a higher-degree integral repair exists for every integral shell,
while leaving its unconditional moment acquisition open.

## Source pointers

- [SCALAR_ENERGY_NORM_ONE_COVER](SCALAR_ENERGY_NORM_ONE_COVER.md)
- [ROTATIONAL_SHELL_KERNEL_LIMIT](ROTATIONAL_SHELL_KERNEL_LIMIT.md)
- [INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md)
- [BALANCED_PAIR_ACQUISITION_EQUATIONS](BALANCED_PAIR_ACQUISITION_EQUATIONS.md)
- [CONDUCTOR_FREE_VALUE_ALLOCATION_READOUT](CONDUCTOR_FREE_VALUE_ALLOCATION_READOUT.md)
- [SPHERICAL_MAXDET_GRAM_CORRECTION](SPHERICAL_MAXDET_GRAM_CORRECTION.md)
- [SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md)
- [GLOBAL_NORM_SIX_FRAME_AUDIT](../sparse-prime-charts/GLOBAL_NORM_SIX_FRAME_AUDIT.md)
- [SYMMETRY_SHELL_MEASUREMENTS](../../SYMMETRY_SHELL_MEASUREMENTS.md)
- [INERT_QUATERNION_TRACES](../../INERT_QUATERNION_TRACES.md)
- [CENTERED_DUAL_SHELL_RECOVERY](../../CENTERED_DUAL_SHELL_RECOVERY.md)

These results leave the global acquisition/optimization problem open.

Author, root, proof-auditor and Socratic-peer full saved-text reviews:
PASS. No global acquisition or optimization theorem is asserted.
