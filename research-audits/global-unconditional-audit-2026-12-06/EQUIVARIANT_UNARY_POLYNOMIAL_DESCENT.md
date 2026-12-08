# Equivariant polynomial banks and paired unary descent

For an arbitrary marked rank-one cyclotomic lattice, halving the field
gives an input-derived homogeneous polynomial bank with exact joint
arithmetic. Every certified degree-d homogeneous relation then yields
at most floor(d/2) isometry classes of proper lower-field children.
No principal ideal, constant embedding metric, or extension-ideal
promise is used. Successful relation acquisition remains separate.

The older [conductor-subline readout](../../EXPANDED_CONDUCTOR_SUBLINES.md)
already prices only one child per root-of-unity exchanged pair. The
composition here adds the complete character spaces at every even
degree, their q-ordering arithmetic, and a partner filter for any
homogeneous relation. No claim of novelty for the pairing itself is made.

## Input chart and required symmetry

Let E=Q(zeta) have dyadic degree n>=4, let F=Q(zeta^2), and put
w=zeta^2. Then E/F is quadratic and w is not a square in F. Let L
be any full O_E-ideal lattice, given by an integral Gram G and integral
isometry J acting as zeta. The ideal may be nonprincipal and the metric
may vary over the embeddings.

Any nonzero written basis word c has n rationally independent scalar
rotations, by irreducibility of the marked scalar polynomial. Its orbit
matrix supplies a rational E-chart in polynomial bit time. Write

    z=x+zeta*y,       x,y in F.

The actual lattice becomes a possibly nonfree rank-two O_F-module.
Keep its generators and every original-coordinate lift. The original
root action is

    T(x,y)=(w*y,x),              T^2=w*I.                 (1)

It preserves both the lattice and the metric. Thus the candidate set
S_B={v in L:0<q(v)<=B} is T-stable. A perturbation preserving only
F-scalars need not preserve T; pairing cannot be applied to its candidate
set without verifying this extra symmetry.

## Complete even-degree character spaces

For degree 2s, s>=1, define S=x^2+w*y^2, P=x*y, D=x^2-w*y^2.
Their transforms are w*S, w*P and -w*D. On this homogeneous degree,
T^2 is w^(2s), so the two eigenvalues over F are +w^s and -w^s:

    V_(s,+)=span_F { S^j P^(s-j):0<=j<=s },
    V_(s,-)=D*V_(s-1,+),             V_(0,+)=F.           (2)

The s+1 positive vectors are independent: the largest x exponent in
S^j P^(s-j) is s+j, with coefficient one. The s negative vectors are
independent since D is nonzero. Distinct eigenvalues and total dimension
2s+1 prove completeness.

D has no nonzero F-rational zero: y!=0 would give (x/y)^2=w, and
y=0 forces x=0. Hence a negative-character relation D*g=0 on S_B
implies the lower-degree positive relation g=0 on S_B.

For any degree-2s relation f, both f and f composed with T vanish on
S_B. The exact projections

    f_+=(f+w^(-s)*(f composed with T))/2,
    f_-=(f-w^(-s)*(f composed with T))/2                 (3)

are relations in (2). At least one is nonzero. Choose a nonzero f_+;
if f_+=0, use f_-/D, which is nonzero of degree 2s-2. Dividing D is
a logical readout of a proved zero relation, not preservation of its
continuous norm bound or arithmetic divisor. The minimal positive bank
is the pencil (x^2+w*y^2,x*y); an axis-factored cubic is not a substitute
for this generic family.

## Complete arithmetic of the bank

For each numerical s acquire

    V_s=span_(O_F){(S(z)^j P(z)^(s-j))_(j=0..s):z in L}.   (4)

Use [joint q-ordering](Q_ORDERING_JOINT_E_VALUE_MODULES.md) on the
actual rank-two O_F-module. It handles its acquired pseudo-basis,
chart denominators, ideal-weighted coefficients and actual global words.
There are s+1 columns of common degree 2s. The binary homogeneous
specialization uses 2s+1 local projective points; alternatively the
ordinary lower simplex has binomial(2+2s,2) points.

The bilinear dual of (4) is the full O_F-integer-valued coefficient
lattice in this bank. For any later a in F^(s+1), a*V_s is the exact
value ideal of f_a=sum_j a_j S^j P^(s-j). Its full Gaussian norm-ray
divisor is Norm_(F/Q(i))(a*V_s), with generator and scaling recorded.
This is the ordinary before-norm CRT assertion: the source variables
are over F and no source conjugation is present.

All metric contractions, coefficient searches and powers retain their
separate costs. Complete arithmetic does not make the normalized sharp
capacity convex in a or promise a strict certificate. For s<=QP(n),
this acquisition costs QP(n) times a fixed polynomial in incoming height;
it uses neither a numerical energy scan nor a supplied ideal generator.

## Readout from any homogeneous relation

Suppose nonzero homogeneous f in F[x,y], of degree d, is certified to
vanish on S_B. Its certificate may come from (4) or another sound
operation. Acquire its distinct F-linear factors, including y=0 when
appropriate, by univariate number-field factorization and the infinity
check. These are exactly the possible nonzero F-rational zero lines.
The numerical degree, number-field dimension, coefficient height and
factor output heights are charged; no rational-point search is hidden.

For a finite slope alpha=x/y, T acts by

    alpha -> w/alpha,             0 <-> infinity.         (5)

There is no fixed line because w is nonsquare in F. If a candidate lies
on a zero line U, its T-rotate is another candidate, so T(U) must also
be a zero line of f. Discard zero lines without a partner. The survivors
form at most floor(d/2) pairs. No surviving pair means S_B is empty.
An irreducible factor of degree greater than one has no nonzero F-word
zero and contributes no child.

Choose one U per pair and acquire the saturated intersection
L_U=L intersect U by exact integer kernels/HNF. Equation (1) gives
an exact lattice isometry

    J:L_U -> L_(T(U)).                                  (6)

One recursive call per pair therefore suffices for exact minimum or
threshold readout. Every candidate energy occurs in a retained child;
every returned word is already an original word. Each child has O_F
rank one and half the parent integer dimension. This remains true for
odd-degree or nonequivariant f. In the equivariant degree-2s bank, its
F-linear zero set is already paired, and there are at most s calls.

There is a smaller exact factorization for the positive bank. Write
f=P^s*G(S/P), where G(U)=sum_j a_j U^j has degree at most s.
Each F-root r of G yields the equation

    beta^2-r*beta+w=0.                                  (7)

It has either zero or two F-roots, exchanged by beta -> w/beta.
A repeated root would imply sqrt(w) in F, so does not occur. The
axis pair P=0 is included exactly when a_s=0. Thus degree-at-most-s
factorization and quadratic field tests acquire all pairs directly.
For a negative-character relation first remove D, reducing the bound
to s-1 children. All these degree and coefficient costs are charged.
The isometry (6) may be verified in the acquired integer child bases;
it follows from the original integral J and equality of the saturated
intersections, not an assumed rational equivalence of two metrics.

## Recursive branching and height control

A further stage is permitted only after a new relation is certified
on that child in the original restricted metric. Its scalar action is
the corresponding power of the original J. The depth is at most
log_2(n)-1. With relation degrees d_l, the number of leaves is at most
the product of max(1,floor(d_l/2)). Polylogarithmic degrees give QP
branching; a uniform QP degree bound also gives a QP product over this
logarithmic depth, with all numerical-degree costs included.

Apply the [all-child original-chart height refresh](ADAPTIVE_NORM_BANK_ACQUISITION.md#refresh-every-child-in-the-original-chart)
at every child. A rank-one F-child with a word through B has a full
independent set of equal-energy scalar rotations. Its last successive
minimum is at most sqrt(B). Exact Gram-LLL and the invariant-core test
either safely reject a wrong child or give basis lengths bounded by
2^O(n)*B. Thus refreshed original-coordinate basis heights depend
polynomially on the initial input and log(B+1), not on products of
successive factor heights. All induced metrics, marks and lift maps
are retained. Intermediate arithmetic and factorization remain charged.

This follows the original-metric strategy of
[search-to-value descent](../../INVARIANT_SEARCH_TO_VALUE.md), using a
certified polynomial relation rather than a minimum-value oracle. At
the Gaussian endpoint exact binary lattice reduction returns the unary
minimum.

## Remaining acquisition obligation

There is a precise cap-dependent degree requirement, from the signed
multiplier argument already used in
[conductor-subline recovery](../../EXPANDED_CONDUCTOR_SUBLINES.md).
Let v have energy mu, put m=[F:Q]=n/2, and take 1<=r<=m. For each
r-element support in the integral basis 1,w,...,w^(m-1), average signs
in t=sum_j epsilon_j*w^j. Scalar isometry and sign cancellation give

    average q((1+zeta*t)*v)=(r+1)*mu.                   (8)

One signed t per support therefore lies through this cap. The t are
distinct by independence of the power basis. Their F-lines are also
distinct: multiplication by v is invertible and [1+zeta*t] determines
t. Including [v] and [zeta*v] gives binomial(m,r)+2 lines. Hence every
nonzero homogeneous binary F-relation on the ENTIRE ball through
(r+1)*mu must have degree at least

    binomial(m,r)+2.                                  (9)

Thus polylogarithmic degree cannot cover the whole cap 2*mu. QP degree
is compatible with polylogarithmic cap ratios; a ratio n^epsilon
already forces super-QP degree, using binomial(m,r)>=(m/r)^r when
r<=m/2. This counts actual zero lines, not ambient tensor coordinates.
Compact products still have at most their degree many binary zero
lines; taking a power does not enlarge a zero set. This does not limit
cap refinement, smaller candidate groups, affine conditions or general
mixtures without binary homogeneous readout.

The operation is input-uniform for arbitrary nonprincipal unary ideals
and varying invariant metrics: it acquires complete arithmetic and
turns every sound homogeneous relation into a bounded proper-child
cover or exclusion. It does not force a nonzero relation, bound the
degree of the first successful relation, or supply a negative sharp
capacity margin. Uniform exact SVP still requires that acquisition
theorem, including below-minimum thresholds. Pairing, saturation and
compact tensor contraction do not replace it.

No numerical experiment or frozen artifact was run or changed. The
parent and peer checked the character decomposition and paired readout.
The proof auditor completed an independent full-text review of the
arithmetic, character spaces, line readout and height refresh. The final
cap-degree paragraph is a direct composition of the cited existing
signed-multiplier argument and binary root counting.
