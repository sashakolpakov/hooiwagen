# Complete fixed-cap CM-order trace balls and cubic reading frames

Every acquired involution-stable order in a finite etale CM algebra over
the dyadic coefficient field has a complete quasipolynomial trace-ball
list at each fixed numerical cap. A nonzero integral field component
costs at least its relative degree, so only bounded total component
degree is active. Integral characteristic coefficients give the candidate
bank and exact field roots give every order element. In the free cubic canonical source,
two sufficiently short spanning order probes then recover original
ordinary-six words. The existence of such probes is not proved here.

This composes the existing Fourier profile lists and finite
characteristic-polynomial readout; no new finite-fibre principle is claimed.
**Review status:** author, root, proof auditor and results auditor
completed full saved final-copy reviews, including the arbitrary-rank
extension (3a)--(3c) and cubic reading frame through (5): all PASS.
The mathematical body is frozen; only this factual review record
followed the completed final-copy reviews.
No mathematical program, experiment, verifier,
build or import was run.

## 1. The order trace metric and integral characteristic coefficients

Let K=Q(zeta_(2n)), n>=4 dyadic, R=O_K, and let E be an acquired cubic
etale K-algebra with positive involution extending conjugation on K.
Let O be any acquired R-order stable under that involution. It need not
be maximal, monogenic or free over R. Give O the integral trace metric

    H_O(a,b)=Tr_(E/K)(a bar(b)),
    q_O(a)=av_K H_O(a,a).                                 (1)

For a nonzero a in O the profile H_a=H_O(a,a) is totally positive and
integral in R, even when a has a zero component in E. Write the
multiplication characteristic polynomial as

    P_a(X)=X^3-e1(a)X^2+e2(a)X-e3(a).

Every e_j(a) lies in R: a is integral over R, and the symmetric
polynomials in its three geometric components are K-elements integral
over the integrally closed ring R.

At one embedding write the three components as a_i and H=sum |a_i|^2.
Cauchy--Schwarz and AM--GM give

    |e1|<=sqrt(3H),    |e2|<=H,
    |e3|<= (H/3)^(3/2).

Consequently, if q_O(a)<=B and M2(H_a)=av(H_a^2), then

    A_K(e1)<=sqrt(3B),  A_K(e2)<=B,
    A_K(e3)<=sqrt(B M2(H_a)/27),                         (2)

where A_K is mean embedding absolute value. In particular the cubic
coefficient bound uses the actual positive profile, not an assumption
that a itself is totally real or has bounded house.

## 2. Unconditional complete acquisition at a fixed cap

Let B>=1 be an integer written cap.

Use the [complete Fourier list](../../FOURIER_SQUARE_RECOVERY.md) at budget
B and retain its totally positive integral profiles of mean at most B.
This list contains every H_a relevant to (1). Compute their second
moments exactly; write S_B for the largest such moment. Zero is handled
separately. Equivalently one can run the coefficient lists separately
for each retained profile, charging all failures.

For each of the three bounds in (2), run the existing integral Fourier
list, form the monic cubics from their coefficient triples, and factor
each cubic in every field component of the ACQUIRED algebra E. There
are at most three components and three roots in each, so at most 27 raw
root tuples per polynomial. Retain only elements whose multiplication
characteristic polynomial equals that polynomial, which leaves at most
six elements: their geometric coordinate tuples are permutations of
one three-element root multiset. This also handles repeated roots and
zero components. Test original O-membership and (1) exactly.

Every a in the required ball contributes its true characteristic
coefficients and appears in the root test. All accepted outputs are
actual order elements in the requested ball. No conjugacy orbit,
maximal-order replacement or surjectivity of the coefficient map is
assumed. The source is always the given O.

With R_B^2=max(3B,B^2,B S_B/27), rounding budgets upward gives total cost

    2^O((1+B^2+R_B^2) log^2(2n)) poly(written input).     (3)

The number of coefficient lists is constant; every failed cubic, root
tuple and membership test is charged. Fixed-degree factorization over
the supplied fields and all written heights have a fixed polynomial
input-bit exponent. The finite factorization/readout is the same prior
mechanism used in the [fixed-resolvent readout](SEXTIC_FIXED_RESOLVENT_AND_PROFILE_READOUT.md).

For each FIXED B, [Cohen's profile theorem](COHEN_SPARSE_POSITIVE_PROFILES.md) bounds the house of
every retained H by a constant C_B depending only on B. Thus S_B<=B C_B
is uniformly bounded independently of n, and (3) is an unconditional QP complete ball list
for EVERY supplied cubic order. S_B is acquired from the finite profile
bank; the algorithm need not know an uncalibrated Cohen constant.
For varying B the explicit cost (3) remains, with no automatic QP claim
merely from B being polylogarithmic.

## 2a. Arbitrary relative rank: only bounded component degree is active

Now let E=product_i E_i be any acquired finite etale CM K-algebra of
relative rank r, with positive involution, and let O be any acquired
involution-stable R-order in E. The trace metric (1) uses this E.
The involution preserves each field factor, as follows from positivity
on its primitive idempotent. Put d_i=[E_i:K].

For an integral nonzero component a_i, its absolute field norm is a
nonzero integer. AM--GM on all n d_i complex embeddings gives

    av_K Tr_(E_i/K)(a_i bar(a_i)) >= d_i.                (3a)

Thus an element of q_O-energy at most B has nonzero components of total
relative degree d<=floor(B). This uses integrality of the original
order element, not an assumption that O is the product of its factor
orders. There are at most (r+1)^floor(B) component subsets to consider;
subsets of larger total degree are discarded. Zero is included separately.

For each remaining subset work in its degree-d product, put all omitted
components equal to zero, and use its multiplication characteristic
polynomial. Its coefficients lie in R. The same full integral positive
profile bank of mean at most B contains the profile of every candidate.
For its degree-j characteristic coefficient, Maclaurin's inequality
applied to the d squared component absolute values, followed by Cauchy,
gives

    |e_j| <= binom(d,j) (H/d)^(j/2),
    A_K(e_j) <= binom(d,j) d^(-j/2)
                  sqrt(B av_K(H^(j-1))).                (3b)

For j=1 this is sqrt(dB), with H^0=1. Compute all moments needed in
(3b) from the acquired profile bank and run the complete integral
Fourier lists at those budgets. At fixed B, only moments through
floor(B)-1 are needed. Their computed bounds may depend on n but are
uniformly bounded independently of n by the same Cohen theorem.

Factor each candidate degree-d polynomial in the active field factors.
There are at most d^d raw tuples and at most d! tuples after the exact
characteristic-polynomial test. This includes repeated roots. Test the
specified nonzero support, restore the zero components, and test membership
in the ORIGINAL O and the requested energy exactly. In particular no
idempotent of the product is assumed to lie in O. Every true element has
its own active subset and characteristic polynomial in these lists.

For each fixed B this gives complete acquisition with total cost

    (r+1)^O(B) 2^(K_B log^2(2n)) poly(written input),     (3c)

where K_B depends only on B and the input-bit polynomial exponent is
fixed. The actual algorithm uses the explicitly computed moment budgets,
not a supplied Cohen constant. Field factorization, every subset,
coefficient polynomial, root tuple, failed membership test and output
height are charged. For varying B the full moment and Fourier-list
costs remain; no automatic QP claim is made for polylogarithmic B.
This is unconditional order-ball acquisition at fixed cap even when r
varies. It does not assert that the ball contains a nonconstant element
or a spanning order frame.

## 3. Turning small order elements into original-word readings

Now specialize to the FREE determinant-normalized canonical source and
its actual order O from the [selfdual cubic normalization](CUBIC_SELFDUAL_INVERTIBLE_NORMALIZATION.md).
For an original word z, let theta=theta(z^2) and gamma=gamma(z^2).
The exact known identities are

    theta in O^vee,   Tr(theta)=0,
    |theta_i|=gamma_i>=0,   Tr(gamma)=2h_z^2.              (4)

The determinant twist is trivialized only in this free oriented scope.
In particular this is the existing theta reading, not a new independent
phase measurement: if tau(w)=u bar(w), then delta=beta/u and
theta=-2delta w^2.

Suppose b1,b2 in O are acquired and 1,b1,b2 form a K-basis of E. The
readings r_j=Tr(b_j theta) lie in R, and trace-pairing nondegeneracy
recovers theta uniquely from Tr(theta)=0 and r1,r2. If q_L(z)<=6, let
T6 be four times the largest fourth moment among the complete integral
positive mean-at-most-six profile bank. This computed bound may depend
on n, but it is uniformly bounded independently of n, by Cohen.
Cauchy--Schwarz gives

    A_K(r_j)<=sqrt(q_O(b_j) T6).                         (5)

Indeed sum gamma_i^2 <= (Tr gamma)^2=4h_z^4. Thus affordable budgets
for two order probes give complete Fourier reading lists. Each theta
then has at most 16 original-word proposals by the existing fixed-cubic
decoder. Exact original membership and energy tests finish the list.
This bypasses an E-ideal allocation step after the readings are supplied.

In the cubic FIELD case, any b in O outside K generates E. The probes
b,b^2 suffice, and q_O(b^2)<=av(H_b^2). Therefore one nonconstant
element in a FIXED-cap order ball supplies a full bounded-energy trace
frame. Section 2 acquires every such candidate and can certify that the
fixed-cap ball contains only K-scalars. In a reducible cubic, a supplied
element with degree-three minimal polynomial gives the same conclusion;
generation is tested exactly rather than assumed from being nonconstant.

The positive operation is unconditional order-ball acquisition. What is
not proved is that every positive original ordinary-six instance has a
nonconstant small order element or an affordable spanning trace frame.
The known order-discriminant bound and selfduality of Ihat, whose metric
is not the order trace metric, do not establish that existence statement.
This memo therefore does not turn (5) into uniform original-word capture.

Full saved final-copy reviews by author, root, proof auditor and results
auditor, including (3a)--(3c), (5), links and final scope: all PASS.
