# Sparse tensor-row subsets need a coverage theorem

The published successive-short-vector guarantee does not force a shortest
word power into the proper field span of a subset of its returned tensor
rows. There is an explicit valid returned frame for which every minimum
power has full support, at EVERY tensor degree. This includes the
logarithmic degree used by the exact-cap power decoder.

The same example has an explicit correction using all the rows: a
geometric-series recurrence recovers each useful tensor direction with
polynomial written work and coefficients of linear bit length in the
degree. Thus the result distinguishes subset selection in an unchanged
frame from compact combinations using the full frame. It does not exclude
sparse original-word measurements, adaptive frame corrections, or tensor
networks that use all coordinates.

Root and the Socratic peer checked the derivation before this note was
saved. Root, the Socratic peer and the proof auditor then independently
completed full saved-text reviews: PASS, with no outstanding corrections.
This is an analytic construction; no mathematical program, source routine,
experiment, checker, or historical replay was executed.

## An integral input and its invariant tensor bank

Let n>=4 be dyadic, K=Q(zeta_(2n)), and R=Z[zeta_(2n)]. Take

    L=R^2,        H=6 I_2,
    q_L(x,y)=6 average_sigma (|x_sigma|^2+|y_sigma|^2).

This is a free integral marked input of original ring rank two. Its
ordinary Gram is 6 I_(2n). Its minimum squared length is six, and every
minimum is a signed coefficient axis, equivalently

    (zeta^a,0) or (0,zeta^a),        0<=a<2n.

Every such word has constant Hermitian profile six. This easy input is
NOT the free unimodular norm-six neighbor family. The point here is to
test an inference from the output guarantee on the whole allowed input
class.

Use the true profile h=6 and any integer degree k>=1. The invariant
tensor bank

    Gamma_k=(L tensor_R ... tensor_R L)^(S_k)

has ring rank M=k+1. Give it the normalized inherited metric from H/h.
In the integral orbit-sum basis F_a, 0<=a<=k, its Gram over K is

    <F_a,F_b>=0 for a!=b,
    ||F_a||^2=binomial(k,a).                              (1)

The actual power (x,y)^(tensor k) has coordinate x^(k-a)y^a at F_a;
the binomial factors are in the Gram, not in these coordinates.
Consequently all minimum powers lie on exactly two K-lines,
K F_0 and K F_k.

These are the module and normalization conventions in
[the balanced tensor audit](BALANCED_TENSOR_WEAK_WORD_READOUT.md).
The source marking is multiplication by one scalar zeta on Gamma_k,
and is not the diagonal action zeta^k on all tensor legs.
This note treats Gamma_k; no corresponding claim about the distinct
actual-power span V_k is made.

## A valid approximate frame with no sparse minimum power

Permute the F_a into E_0,...,E_(M-1) so that their squared lengths
w_i are nondecreasing. The multiset of w_i is the binomial row. Its
adjacent ratios satisfy

    w_(i+1)/w_i<=k,                                     (2)

because the strictly increasing half of that row has adjacent ratio
(k-a)/(a+1)<=k; the other entries repeat these values. The wrap from
w_(M-1) back to w_0 has ratio at most one.

The ordinary lattice is an orthogonal sum of n coordinate axes of
each squared length w_i. Its successive canonical normalized
determinants are exactly sqrt(w_i), each repeated n times. One can
check this directly by Cauchy--Binet: every nonzero integral Pluecker
coordinate has absolute value at least one, so a rank-j sublattice
has squared covolume at least the product of the j smallest diagonal
weights; the coordinate prefixes attain these bounds.

Define, with indices modulo M,

    b_i=E_i+2 E_(i+1).                                  (3)

The matrix I+2C, where C is the cyclic coordinate shift, is invertible
over Q. Hence the ordered list

    zeta^a b_i,       i=0,...,M-1,  a=0,...,n-1,

is an ordinary rationally independent list of nM integral words.
Orthogonality and (2) give

    ||b_i||^2=w_i+4w_(i+1)<=(1+4k) w_i.                 (4)

For N=nM, the actual published factor is

    Phi_N=(sqrt(N)+7)^2/(2 pi).

It exceeds sqrt(N), and n>=4 gives

    Phi_N>sqrt(N)>=sqrt(4(k+1))>sqrt(1+4k).

Thus every row in this ordered list satisfies the published
Theorem B(b) guarantee

    ||row_j||<=Phi_N nd_j(Gamma_k).                     (5)

The list need not be a Z-basis or generate Gamma_k; the source theorem
requires independent returned words. Its entries and their acquisition
from the displayed input are explicit. This is a permissible output
under the source guarantee, not a claim about the particular output of
one implementation. The exact statement and primary source link are in
[the published boundary](../../PUBLISHED_BOUNDARY.md).

The exact inverse is the finite geometric series

    (I+2C)^(-1)
       =[sum_(j=0)^(M-1) (-2)^j C^j]/[1-(-2)^M].       (6)

The denominator is nonzero. Every entry of (6) is nonzero, since each
position receives exactly one of the M distinct powers of C.
Therefore EVERY original coordinate axis E_i has all M nonzero
K-coordinates in the b-frame. In particular this holds for F_0 and F_k
and every nonzero scalar multiple of either.

It follows that no subcollection involving fewer than M distinct
b_i-lines contains a minimum power in its K-span. Equivalently, every
subcollection of returned rows whose K-span is proper misses every
minimum power. Some proper subsets of the nM ORDINARY rows can still
span all M field directions; those have no nonzero K-linear annihilator
and do not give the proposed binary relation.

This conclusion holds for every k. In particular k may be the first
integer satisfying the exact-cap inequality at B=6,

    n(11n(k+1))^2<(7/6)^k.                              (7)

At that logarithmic degree M is already polylogarithmic. Full support M
does NOT contradict a bare polylogarithmic support bound or the cost of
enumerating every subset. It defeats the needed PROPER-subspace capture:
none of those proper field spans is successful.

## An explicit correction using all rows

Equation (6) also gives the positive repair

    [1-(-2)^M] E_i
       =sum_(j=0)^(M-1) (-2)^j b_(i+j).                (8)

All coefficients and the denominator have O(M) bits. For a fixed i,
the numerator is computed by the backward recurrence

    W_(M-1)=b_(i+M-1),
    W_j=b_(i+j)-2 W_(j+1),       j=M-2,...,0.

This uses one module-valued accumulator and O(M) module additions and
scalar multiplications. The accumulator has M field coordinates, whose
storage, field arithmetic and written heights are charged. Calling this
a first-order or one-accumulator recurrence does not turn a field
element into one rational parameter or hide its coordinates.

The numerator alone determines the desired projective direction;
exact division by the known denominator recovers E_i. Either operation
has polynomial written cost. Applying it to the two known endpoint
indices recovers the original minimum axes on this explicit input.
Doing it at every index costs only another factor M.

The correction is constructed from the displayed frame relation and
original tensor basis. On a general input, that relation to a useful
direction is not supplied by Theorem B(b). This example supplies no
uniform rule for acquiring an equally useful correction there.

## What subset acquisition would actually have to prove

Given any acquired proper K-subspace S of Gamma_k containing a minimum
power, an annihilator of S gives a nonzero homogeneous binary polynomial
P(X,Y) of degree k vanishing on that minimum. Its K-rational projective
zeros give at most k original lines. This is the existing
[binary-form readout](../../BINARY_FORM_DESCENT.md), with the fixed-profile
line realization priced in the
[balanced tensor audit](BALANCED_TENSOR_WEAK_WORD_READOUT.md).

A successful subset theorem would therefore need a property of the
ACQUIRED, possibly corrected frame ensuring such a proper S exists.
The numerical B(b) bounds alone do not provide it, by (3)--(7).
The example does not disprove a theorem for a specific additionally
structured source output or a separately acquired correction bank.

The indices here name tensor basis rows. They are not physical
coordinates of an original word, individual dual measurements, or
positions in a scalar orbit. The previously acquired
[sparse orbit windows](SPARSE_ORBIT_WINDOW_ACQUISITION.md) and
[deterministic sparse catalogue](DETERMINISTIC_SPARSE_WINDOW_CATALOGUE.md)
retain their own guarantees and are not contradicted.

## Prior credit and precise contribution

The geometric-series inverse in (6) is elementary; it is not a new
inverse algorithm. Existing
[binomial-pivot search](../dyadic-single-row/CLASSICAL_BINOMIAL_PIVOT.md)
already uses sparse numerators, binomial denominators and coefficient
recurrences for full-support expressions. The
[sparse-leaf first-shell comparison](SPARSE_LEAF_TENSOR_FIRST_SHELL.md)
already separates bounded support from compact products using all
coordinates.

The contribution here is the explicit all-degree frame that meets the
ACTUAL ordered published guarantee while all minimum powers have full
field support, together with its affordable dense correction. This
locates the extra coverage obligation for unchanged-row subset search.
It is not a lower bound for exact SVP or for recursive tensor methods,
and it does not establish the requested global algorithm.
