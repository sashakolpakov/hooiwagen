# Independent audit of weighted two-pass recovery

The known-alphabet and unknown-common-magnitude claims in [WEIGHTED_TWO_PASS_SHEAR_CHARTS.md](../../WEIGHTED_TWO_PASS_SHEAR_CHARTS.md) passed independent proof audits. They strengthen the unit-weight theorem without changing its two-pass presentation hypothesis or the numerical modulus cost of the graph application. No published manuscript was changed.

For a supplied finite alphabet A, a cut path contains at most 16r edge factors. The augmented port matrix has two endpoint entries per column and at most n/8+2 rows. While at least n columns remain, a minimum-degree-three core contains two short non-tree edges and their tree paths. These give O(log D) columns with fewer incident rows. A fixed minor-based rule supplies a nonzero integer relation of polynomial bit length, even though its coefficients need not be small. Delete a supported pivot and restore temporarily peeled edges. The resulting more than D-n independent relations contain r field-independent matches. Enumerating their path, port and weight descriptions costs

\[
\exp\!\left(O\!\left(r^2\log(2D)
 [\log(2D)+\log(2+|A|)]\right)\right)
\operatorname{poly}(\beta+\operatorname{bits}(A)).
\]

This is a bound on descriptions, not endpoint one-norms. The signed-permutation extension preserves it. The list stage works with supplied reference and written markings on arbitrary eligible modules; recognizing a systematic graph then uses the actual Gram. The previous six numerical checks used only signs, so they are not tests of arbitrary integer weights.

For the unknown alphabet {−lambda,+lambda}, a formal two-pass matrix S(T) gives a marking J(T) of degree at most 4D and polynomial coefficient one-norm at most H0=(D+1)^4, provided the reference marking is a signed permutation. Try small integer magnitudes through 2H0+1. If some observed marking entry v has absolute value greater than one, its leading degree and absolute leading coefficient range over 1..4D and 1..H0. At a larger true magnitude, the integer-root estimate for (abs(v)/a)^(1/k) is within H0+1 of lambda. This yields a polynomial-size list, with polynomial dependence on written bit length.

If all observed entries have absolute value at most one, a larger true magnitude forces the entire formal marking to be constant. Perform the path/minor search over Q(T); irreducibility of the cyclotomic polynomial over this purely transcendental extension supplies a full field-rank tuple. For the true tuple, P(T)=U(T)W(T)^{-1}=S(T) identically, even if W becomes singular at the actual lambda. Retain only integral polynomial unimodular intertwiners. The observed numerical integral Gram is then used in the polynomial systematic-chart equations. A nonzero equation has polynomially many integer roots obtainable by deterministic rational polynomial factorization; test each against all equations. If every equation is an identity, P(0) is already a verified chart. The private magnitude need not be recovered or have bounded bits in this identity case. Higher ring rank is covered by this symbolic argument; it does not rely on scalar centralizer rigidity.

Degrees and coefficient bit lengths stay polynomial under the fixed number of determinant and inverse operations. A chart gives the whole shortest shell by coefficient enumeration through m², with additional D^{O(m²)} work. If m and the split are omitted, test all splits at successive moduli, completing each modulus before increasing it. By the true modulus a chart passes. This does not establish polynomial dependence on log m, or recovery for independently varying unknown edge weights drawn from no supplied alphabet. The unknown-magnitude identity specialization here uses an integral Gram; the separate rational common-scale observation is not being silently folded into it.

For fixed rank and a polynomial-size supplied alphabet, or an unknown common magnitude, the chart stage is deterministic quasipolynomial in dimension with polynomial bit dependence. Polylogarithmic rank and modulus retain a quasipolynomial exact-SVP bound. The original unrestricted metric and presentation problem remains open.
