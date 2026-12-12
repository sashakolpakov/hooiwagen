# Pure powers of a true isolated-line relation

An isolated minimum can have a one-sparse primitive relative-norm relation
which NO pure power certifies by an unconditional real-ball norm bound.
The [six-factor mixed repair](MIXED_SIX_FACTOR_ISOLATED_LINE_REPAIR.md)
does certify the same entire family, with an explicit rational SOS and
strict factor (8/27)^m. This note therefore motivates a successful mixed
construction; it is not a tensor-certificate impossibility claim.
This answers the narrow amplification question while retaining mixed
products, other relations, zero-locks and exact arithmetic constraints.
It extends the evaluation obstruction in
[zero-lock polynomial acquisition](ZERO_LOCK_POLYNOMIAL_LATTICE_ACQUISITION.md#exact-limits-of-some-reference-choices)
to a polynomial which really vanishes on an already isolated minimum line.

## Powering does not improve the sharp pointwise constant

For a nonzero homogeneous Gaussian-integer-valued polynomial P of degree D,
put C(P)=max_(q(x)=1) |P(x)|^2 over real coefficient vectors. Compactness
gives the maximum, and

    C(P^s)=C(P)^s.                                    (1)

This is about the BEST pointwise constant, not just one Gram choice.
Every proof of |P(x)^s|^2<=kappa_s q(x)^(sD) on all real vectors must have
kappa_s>=C(P)^s. Thus C(P) B^D>=1 prevents every strict integrality test
kappa_s B^(sD)<1 of this form.

Full value-ideal normalization does not add a power-specific divisor.
Let J=(P(x):x in L) be its Gaussian value ideal. At each Gaussian prime,
the minimum value valuation is multiplied by s on replacing P by P^s;
therefore

    (P(x)^s:x in L)=J^s.

If P is primitive, every pure power remains primitive. This conclusion
allows arbitrary scalar integer-valued normalization, not merely visible
coefficient-content division. It does not describe newly acquired mixed
polynomials or integer consequences conditional on other known zeros.

## A growing dyadic family with a genuinely isolated line

Let E be any dyadic cyclotomic field containing Q(i), [E:Q(i)]=m, and
use the free module O_E^2. For an integer M>=2 take the Hermitian matrix

    H_M = [ 2M          M(1+i) ]
          [ M(1-i)      2M+1   ].

Let q be the averaged Hermitian energy and q_can the ordinary coefficient
squared norm. Write

    q(x,y)=M q0(x,y)+q_can(y),
    q0=av(2|x|^2+2|y|^2+2 Re((1+i)x conjugate(y))).

The local eigenvalues of q0's matrix are 2+sqrt(2) and 2-sqrt(2), so q0
is positive. On O_E^2 it is an EVEN integer: coefficient averaging of
an integral cyclotomic element, including i*x*conjugate(y), is integral.
Hence q0>=2 on every nonzero word. If y is nonzero, q_can(y)>=1 and
q>=2M+1. If y=0, q=2M q_can(x), with equality 2M attained at x=1.

Thus the exact minimum is B=2M and every shortest word lies on the one
E-line y=0. No probabilistic isolation promise is used.

The polynomial P(x,y)=Norm_(E/Q(i))(y) is a one-sparse coefficient of the
relative-norm bank. It vanishes on every shortest word and is primitive,
since its value at (0,1) is one. Completing squares gives

    q(x,y)=av(2M |x+(1-i)y/2|^2+(M+1)|y|^2).

AM--GM across the relative embeddings consequently yields

    |P(x,y)|^2 <= (M+1)^(-m) q(x,y)^m.               (2)

The rational coefficient point x=-(1-i)/2, y=1 has q=M+1 and P=1,
so (2) is sharp. This point is not an integral lattice word. At the true
minimum threshold,

    C(P) B^m = (2M/(M+1))^m >1.                     (3)

Every P^s is primitive, and (1)--(3) exclude ALL strict pure-power tests
based on a bound valid throughout the real ball. The sharp local symmetric
tensor contraction already attains (2), so reacquiring that pure-power
Gram cannot help here. Fixed M=2 gives the gap (4/3)^m with bounded metric
coefficients as the conductor grows.

This is a limitation of the declared polynomial ray and real-ball proof
route, not of tensor certificates generally or of this easy lattice
family. The even-integrality argument above solves the example directly.
Other coefficient relations, mixed tensor products, Veronese corrections
coupled to arithmetic, and zero-lock restrictions remain available. A
real evaluation obstruction must be rechecked after every such restriction.

No frozen artifact or numerical experiment was changed.
