# A uniform sparse tensor cover for every binary Gaussian metric

For every positive binary Hermitian matrix H over Q(i), an input-derived
product of at most 24 distinct Gaussian linear forms, of total degree
768, has a strict reacquired tensor bound at the Gaussian minimum.
It yields a complete finite line cover over O_E^2 for every dyadic
E containing Q(i). The construction rounds metric-dependent weights;
its degree is independent of coefficient height and conductor.

This subclass was already solvable by the binary Gaussian solver,
coefficientwise in the cyclotomic power basis. The new conclusion is a
UNIFORM acquired sparse tensor certificate, not a new SVP complexity
class. It does not cover arbitrary E-valued Hermitian metrics or an
unrecognized tensor structure in a marked input. No numerical run is used.

## Acquired reduced coordinates

Use the linear-first convention h(x,y)=x^T H conjugate(y). Given H,
the existing [binary Gaussian solver](gaussian-binary-reduction/THEOREM.md)
finds a primitive shortest Gaussian vector v. Its energy a is positive.
Gaussian Bezout extends v to a basis of Z[i]^2. Size-reduce the second
basis vector by a nearest Gaussian multiple of v. In the resulting
unimodular coordinates,

    H/a = [[1,z],[conjugate(z),c]],
    c>=1,  |Re z|<=1/2,  |Im z|<=1/2.                     (1)

The inequality c>=1 uses the actual shortest-vector acquisition, not
merely the delta=3/4 stopping condition. Basis completion and metric
transport have polynomial bit cost. Retain the original coordinate map
and checked energy-a word.

For E=Q(zeta_(4e)), O_E=Z[i][zeta] has Gaussian basis
1,zeta,...,zeta^(e-1). A Gaussian-constant H gives

    av h(x,x)=sum_(j=0)^(e-1) h(x_j,x_j)

on its Gaussian coefficient pairs x_j. Thus its minimum on O_E^2
already equals a. The certificate constructed below independently
retains an integral line cover and original-coordinate readout.

## Four vertex certificates and convex metric weights

Put z_0=(1+i)/2 and, for u in {1,i,-1,-i}, let

    V_u=[[1,u*z_0],[conjugate(u*z_0),1]].

The normalized reduced metric in (1) is a convex combination of these
four vertices plus the nonnegative form (c-1)|y|^2. The weights are
explicit rational numbers. For z=r+i s, put p=1/2+r, q=1/2+s;
the four weights at the four sign corners are pq,p(1-q),(1-p)q,
(1-p)(1-q).

The existing [six-factor identity](MIXED_SIX_FACTOR_ISOLATED_LINE_REPAIR.md)
uses

    f_0=x*y*(x+y)*(x-i*y)*(x+(1-i)*y)*((1+i)*x+y).

For H_0=2V_1 it proves |f_0|^2<=h_(H_0)^6/216. Equivalently,

    |f_0|^2 <= (8/27) h_(V_1)^6.

Set f_u(x,y)=f_0(u*x,y). The linear-first metric transformation gives
h_(V_1)(u*x,y)=h_(V_u)(x,y), hence

    |f_u|^2 <= (8/27) h_(V_u)^6                         (2)

for all four vertices, with integral Gaussian factors.

## Constant-denominator rounding and tensor reacquisition

Set S=128. Round the four convex weights lambda_u to s_u/S, where
s_u are nonnegative integers summing to S, by flooring and allocating
the remaining units to the largest fractional remainders. Then
|s_u/S-lambda_u|<1/S for each u, and the total absolute error is <4/S.
The procedure uses exact rational arithmetic and deterministic tie order.

Every vertex has largest eigenvalue 1+1/sqrt(2). The metric in (1)
dominates (1-1/sqrt(2)) times the identity. Therefore

    h_(V_u) <= (3+2sqrt(2)) h_(H/a) < 6 h_(H/a).

The rounded weighted metric consequently satisfies

    sum_u (s_u/S) h_(V_u)
       <= (1+24/S) h_(H/a) = (19/16) h_(H/a).             (3)

No large denominator in the exact convex weights is turned into a
large tensor multiplicity. The fixed rounding error is absorbed by
the uniform geometric margin.

Form the Gaussian polynomial

    f=product_u f_u^s_u,  k=deg f=6S=768.

Weighted AM--GM, (2), and (3) give

    |f|^2 <= rho_0^S h_(H/a)^(6S),
    rho_0=(8/27)*(19/16)^6 < 7/8.                         (4)

This is a pointwise inequality on the full complex space. The strict
rational comparison follows from 64*19^6 < 189*16^6; no floating-point
margin or metric-dependent approximation is used.

For degree k on complex rank two, the exact local Fock norm satisfies
||f||_Fock^2 <=(k+1) max_(h_(H/a)=1)|f|^2. Thus

    ||f||_Fock^2 <= 769*rho_0^128
                     < 769/65536 < 1.                    (5)

Here (7/8)^8<1/2, hence (7/8)^128<2^(-16). This is SAME-VARIABLE
reacquisition of the weighted product, not multiplication of the old
vertex Hilbert norms. Formula (5) uses the established
[Fock/sphere relation](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md).

Let P=Norm_(E/Q(i))(f). It is Gaussian-integer-valued on O_E^2.
The metric and coefficients are Gaussian-constant across all relative
embeddings, so the exact relative-norm kernel score at cap a is the
e-th power of the local score in (5). It is strictly less than one for
EVERY conductor. Therefore P=0 for all words of energy at most a.
No arithmetic value division is needed; any subsequently acquired
normalization may only strengthen this particular bound.

## Exact acquisition and saturated readout

All choices are acquired from H: the Gaussian reduced coordinates,
four rational convex weights, their fixed-denominator rounding, and
the written product. There are at most 24 distinct linear factors.
Its local binary coefficient array has length 769. Exact local
contraction is polynomial in this fixed degree and the metric bit
height; the relative field norm is its e-th power. No high-dimensional
physical tensor is expanded and no unknown pointwise optimizer is used.

Each factor row is Gaussian-primitive, as are its unimodular transports.
Gaussian Bezout gives a saturated kernel generator and integral
completion. Over O_E its kernel is the free E-line generated by that
vector. Acquire all at most 24 children and transport them back to the
original coordinates. Each child metric is c_ell times the canonical
rank-one metric, for the explicitly computed scalar c_ell=h(v_ell,v_ell).
Its exact minimum is c_ell. An original checked word attains a; one
factor is y, so the shortest first-coordinate line is among the children.
The cover and exact child minima give a complete original-word readout.

Total acquisition and verification cost is polynomial in the conductor
and written Gaussian metric height. This statement assumes the free
O_E^2 chart with the displayed Gaussian-constant metric, or a verified
integral isometry to it. Finding such a structure in an arbitrary marked
input is not assumed free. The fixed-dimensional binary solver already
solves this subclass; the result here is uniform sparse tensor capture.

## The extension that is not supplied

For a varying E-valued metric, independently reducing each embedding
can produce unrelated Gaussian charts. They do not automatically glue
to one integral global E-coordinate map. Approximating charts or
coefficients in E introduces image ideals and denominators, whose
arithmetic/metric cost cannot be ignored. Likewise one set of integer
tensor multiplicities need not realize independent embeddingwise convex
weights. The present theorem establishes the Gaussian-constant case,
not that unresolved global transition.

The proof auditor independently checked the rounded four-vertex
mechanism, all constants, and the need for full binary minimum/basis
acquisition. Root full-read the saved theorem and checked its rotations,
rounding, metric domination, Fock bound and saturated line readout.
The auditor also full-read the saved theorem and accepted these claims.
No computation or frozen experiment was run.
