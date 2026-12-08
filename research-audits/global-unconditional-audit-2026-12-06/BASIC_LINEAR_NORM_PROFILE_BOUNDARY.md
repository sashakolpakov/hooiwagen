# Exact boundary locus of the basic linear norm-value profile

Large shifts and higher tensor degree do not, by themselves, force all
actual first-minimum profiles onto a PSD-image boundary in the basic
family below. Its boundary locus is an explicitly acquired small linear
subspace. This classifies that representation, not the richer profile
families with quadratic norm aggregates or other comparison energies.

## The family and its zero-reference supports

Let K>=2 and use only the observables

    Q^K,  t^(2K),  q(x)*t^(2K-2),  t^K W_i(x,t),
                                                  1<=i<=k,

where Q=q+lambda*t² and the W_i are rational homogeneous degree-K norm
polynomials or norm products. Use their declared bilinear Gram with
columns W_i, t^K and x_j*t^(K-1), together with the original or a
supported corrected reference. Define

    U=span_Q{t^K, x_j*t^(K-1)},
    L={ell : ell(x)*t^(K-1)+c*t^K belongs to span_Q{W_i}
                                                   for some c in Q},
    V=G^(-1)L.

Column dependencies from the exact dual Gram acquire this intersection
and its linear coefficients without expanding a global monomial basis.
Thus V is input-computable with the previously priced linear algebra,
and dim V<=k. With a nonzero common top part W_i(x,0), one independent
top-coefficient cancellation is necessary, giving dim V<=k-1.

At reference coefficient a=0, the observable Gram has no diagonal
block on the norm-column quotient by U. A PSD matrix with a zero
diagonal block has zero cross-block there. Hence every PSD combination
must have sum_i r_i W_i in U. Its polynomial reduces to

    [c*q(y)+ell(y)*t+b*t²]*t^(2K-2).                  (1)

The corresponding quadratic Gram on U is unique. If it is nonzero PSD
and vanishes at (x,1), necessarily c>0 and

    ell=-2c*G*x,   b=c*q(x).

It is therefore exactly c*q(y-x*t)*t^(2K-2). Its actual zero at t=1
is the single acquired point x. Conversely every x in V has a support
of this form, after choosing the appropriate linear combination and
constant coefficient. Algebraic support coefficients cause no ambiguity:
the center is acquired algebraically, and rational/integer membership
can be checked exactly.

## When this is the entire actual boundary

Combine (1) with an applicable a>0 exclusion from
[POSITIVE_REFERENCE_BOUNDARY_READOUT](POSITIVE_REFERENCE_BOUNDARY_READOUT.md).
For the canonical reference, quarter-turn invariance of all top columns
excludes nonzero real zeros of a>0 supports. For the corrected references,
the common-positive-top theorem excludes nonzero rational zeros at
d>=4. Independent embedding phases also give corrected exclusion for
varying E-linear norm-map tops when [E^+:Q]>=2.
Each of these hypotheses also forces the column span to be proper in
the active reference space, by the same Riesz argument. Consequently
PSD requires a>=0, so no negative-reference supports are omitted.

Under one of these hypotheses, the rational nonzero words whose actual
profiles lie in the relative boundary of the PSD image cone are exactly
the rational points of V. Every actual nonzero word outside V has a
relative-interior profile. Over the reals the zero-reference result
uses V tensor_Q R; the corrected rational exclusion is not extended
to arbitrary real vectors.

This is a statement about the PSD image cone. Separate admissibility
inequalities can have their own boundaries, and extra polynomial
positivity facts may be useful there. Those possibilities are retained.

## Consequence at a threshold containing a minimum

Suppose the metric is invariant under a dyadic field of degree f and
the admissibility conditions hold for every source candidate through
B>=mu. A shortest word and its first f scalar rotations are independent
over Q and have the same energy. If dim V<f, at least one of those
actual shortest words lies outside V. Its eligible integer profile is
therefore in the relative interior of the PSD image cone.

For an original unary degree-d input, f=d. With k<d the basic family
cannot force absence of eligible interior profiles at a threshold
containing a minimum. A nonzero common top improves this condition to
k<=d. After half-field positional perturbation in
[INVARIANT_SEARCH_TO_VALUE](../../INVARIANT_SEARCH_TO_VALUE.md), only
the half-field action is preserved. Its minimum orbit spans a line of
Q-dimension d/2, so the condition becomes dim V<d/2. Polylogarithmically
many linear norm values still fall below this dimension at growing degree.

The conclusion is independent of shift height and tensor degree. It
does not preclude certificates below the true minimum, quadratic norm
aggregates, different Gram representations of the observables, richer
comparison energies, or restrictions whose eligible words contain only
part of a minimum orbit. In particular it is not an obstruction to the
complete compact-certificate approach. It identifies why merely enlarging
shifts or raising these linear norm values does not supply its missing
interior-to-boundary mechanism.

The root and proof auditor independently checked the PSD block argument
and the original-field versus half-field orbit dimension. No numerical
experiment is asserted.
