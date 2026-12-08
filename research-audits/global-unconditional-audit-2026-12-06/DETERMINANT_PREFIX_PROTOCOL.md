# Prospective determinant-prefix check

The proposed certificate retains the full ring-valued determinant against a
supplied anchor, rather than a low-dimensional physical projection. This is
a test of a sufficient bound, not a new exact-SVP algorithm.

Use exactly the degree-eight mixed graph fixed in
`../dyadic-single-row/check_integral_bulk.py`: downstairs modulus 8 and slope
`(3,1,0,2,0,6,2,2)`. Fold to the ordinary scalar graph at modulus Q=16.
Independently enumerate its entire physical ball through energy 28. Use
**every shortest vector** as an anchor: this intentionally favorable oracle
benchmark does not test acquiring an anchor from an unknown shell.

For every binary first-track prefix x0 and anchor v, let
`zv=(v2-H*v1)/Q` in the free graph coordinates. The prefix graph is
`(x0,H*x0)+2 Gamma_H(Q/2)`. Its determinant coset divided by Q is

    -zv*x0 + (v1, 2*zv).

Its containing ideal is `J=(v1,2*zv,zv*x0)`. Set
`hv=v1*conj(v1)+v2*conj(v2)`. Every branch word with nonzero determinant
has energy at least `Q^2*N(J)^(2/n)/N(hv)^(1/n)` by Cauchy–Schwarz and
AM–GM. Compare its n-th power with `28^n` using exact integers.

Record the number of anchors, prefixes, exact tests, ideal norms, and whether
this bound rejects the nonzero-determinant part through 28. Also record
whether zero belongs to the exact determinant coset; an off-line rejection
alone does not reject the whole branch if a same-line word is possible.
Do not interpret supplied shortest anchors, a failed sufficient bound, or
this one predeclared existing input as a distributional success estimate.
