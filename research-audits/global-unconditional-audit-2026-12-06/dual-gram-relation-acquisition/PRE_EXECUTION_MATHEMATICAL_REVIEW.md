# Independent mathematical review

The input-only acquisition and the independent checker were reviewed before
the single frozen execution. No result or timing is asserted in this note.

The balanced quartic kernel is independently verifiable from the original
eight-dimensional inverse Gram. Each norm column is a product of four
conjugate linear forms. Scalar invariance makes the dual pairing of two
embedding forms zero unless the embeddings are conjugate. Consequently the
four-by-four permanent has exactly one possibly nonzero term. Dividing that
term by `4!` gives the canonical symmetric-tensor pairing. The balanced
pairing is `3/32` of this pairing; the global-circle pairing is four times the
balanced pairing. This derivation does not use the solver's Hermitian-inverse
field-norm formula.

The HNF transform must be unimodular on all 25 columns. Its nonzero rows,
together with the independently checked zero identities, give the full
integer polynomial image lattice. Choosing an arbitrary independent subset
would not establish the same acquisition guarantee. Clearing denominators
and dividing the gcd of polynomial coefficients is valid here because it
explicitly proves coefficientwise integrality.

For the native metric, write `w=z1-sqrt(2) z2`, `v=z2`. At unit anisotropy,
each conjugate linear factor in the grid has dual squared norm at most
`4(1+(sqrt(2)+sqrt(32))^2)=204`. The column `P_10` has the smaller bound
`28^4`. Restriction to `w=0` is

    P_ab = r_ab Norm(v),
    r_ab=(a^2+b^2+2)^2-8a^2,   r_10=1.

Thus the integral polynomials `P_ab-r_ab P_10` span the eight-dimensional
restriction kernel. Their canonical squared norms are below `2^44` by the
triangle-square bound and `|r_ab|<2^11`. They have no pure-v monomial, so
changing the metric to `2^64 ||w||^2+||v||^2` reduces their squared norms by
at least `2^64`. Their balanced squared norms are therefore below `2^-20`.
The rank-nine LLL estimate `||b_i||^2 <= 2^8 lambda_i^2` guarantees eight
strictly passing outputs. A ninth independent zero relation is impossible
because an actual energy-one word has a nonzero bank profile. This prediction
concerns the native bank; it is not silently transferred to the different
bank obtained from the dense transported chart.

The selector needs a real-zero operation, not only complex ideal reduction.
For example its native quartic can be written

    (a^2+b^2+2)^2-8a^2 = (a^2+b^2-2)^2+8b^2.

The complex hypersurface is positive-dimensional, whereas its real zeros
have `b=0, a^2=2`. Every accepted preprocessing step therefore records an
exact positive rational weighted-square identity. Subsequent two-way ideal
certificates concern these real-equivalent replacement equations. The
independent checker separately verifies all real roots and the saturated
intersection of each returned line with the original integral lattice.

For the isotropic control, every nonzero coefficient-integral quartic has
`24*kappa_canonical` a positive integer. Hence its balanced squared norm is
at least `1/256`; at cap four the strict relation test cannot pass. This is
a failure of this supplied degree-four norm test, not exclusion of the many
actual short words.

The graph control's full determinant gives a scale of four. In ring rank
two this is not, by itself, a universal minimum lower bound of four. The
independent control instead checks its whole physical ball through energy
five and an explicit original-coordinate word of energy six.

The checker also binds the original marked inputs, provenance-only
transports, kernel and lattice certificates, all strict acceptance flags,
line-cover semantics, and three corruptions. Unsupported selection and
missing or timed-out case records remain explicit. LLL operation totals and
intermediate maximum bit heights are producer instrumentation, apart from
the exact final-basis, Gram--Schmidt and count-identity checks.

This panel tests acquisition from marked inputs without supplied relations.
It does not establish uniform successful capture on arbitrary lattices.
