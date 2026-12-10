# Compressed odd-power tags, primitivity and projective readout

Constructive companion, 10 December 2026. Odd coordinate powers preserve primitive original words in an exact N-column value lattice and admit an original PROJECTIVE-line reader. The numerical degree can be large without expanding the full Veronese dictionary. The repetition tuple reader is already present in the cited code-separated tensor source; the composition here is its actual full-basis arithmetic, projective inversion and determinant-free marked-line processing. A recognizable dense-word control is included with its normalized-minimum scope. No mathematical execution was used to prepare this result.

## 1. Actual source, small dictionary and exact value lattice

Let an ordinary lattice L have its ACTUAL basis b_1,...,b_N and any positive rational original Gram G. A source word x=sum_i z_i b_i has z in Z^N. Choose a dyadic cyclotomic ring R=Z[zeta_(2n)], n>=4, as an artificial scalar extension; no original ring action is needed. For a numerical ODD integer h>=1 use

    Psi_h(z)=(z_1^h,...,z_N^h) in R^N.                         (1)

These are selected pure coordinates of the degree-h tensor, not its full expansion. Every tag is integral, and Psi_h(e_i)=e_i. Therefore its ACTUAL joint value module is

    Gamma_h=span_R{Psi_h(z):z in Z^N}=R^N.                     (2)

The basis vectors are actual source values. An ordinary basis of Gamma_h is zeta^a e_i, 0<=a<n. The source-value map and its full module are thus acquired directly. There is no Newton-grid enumeration or assumption that arbitrary integer combinations of tags are tags. A written unimodular rechart z=U t has the same property, with original-coordinate lifts U; all rechart heights are charged. For an arbitrary proper coordinate sublattice, (2) may fail and is not asserted.

## 2. Every primitive original word stays primitive

A nonzero original minimum has gcd_Z(z_1,...,z_N)=1, since division by a common prime would shorten it. Hence gcd_Z(z_1^h,...,z_N^h)=1. An integer Bezout row on these powers gives an R-linear retraction onto R Psi_h(z), so

    Gamma_h intersect K Psi_h(z)=R Psi_h(z).                   (3)

Thus the compressed map preserves the global saturated marked line of every primitive word, including every original minimum, at every odd degree. This proves saturation inside the ACTUAL module, not just a direct ideal overmodule. The Bezout row is used to prove (3); it is not supplied to the acquisition algorithm. This argument also proves primitivity for even powers, but the cheap signed projective reader below uses oddness.

## 3. A supplied field line has an exact original reader

Let W be an acquired K-line in K^N, with a nonzero field vector w on it. Choose i with w_i!=0. For every j test whether r_j=w_j/w_i belongs to Q. If not, W contains no nonzero tag (1). For each rational r_j, test whether it is an h-th power in Q by perfect-power tests on its reduced numerator and denominator. Since h is odd, a rational root t_j is UNIQUE when it exists, with its sign determined; zero is allowed. In particular t_i=1. Reject any failed test.

If every test passes, clear the rational denominators of t=(t_1,...,t_N) and divide its integer coordinates by their gcd to obtain a primitive z*. Then

    {z in Z^N : Psi_h(z) in W}=Z z*.                          (4)

Indeed an actual nonzero tag on W has (z_j/z_i)^h=r_j, and oddness forces z_j/z_i=t_j. Conversely every integer multiple of z* has its tag on W. The primitive vector generates the entire integer line. Its two signs give the least nonzero ORIGINAL words in that section. Check the actual original-coordinate lift and any prescribed cap using G. There is no h^N enumeration of independent roots or signs, and no enumeration of unknown field phases.

Under a unimodular rechart, apply U to the recovered integer generator before evaluating the original metric. All field operations, rationality tests, perfect-power tests, gcds and coordinate lifts have polynomial cost in N,n,numerical h and the written heights. Heights of a candidate line and all rejected branches are part of that price. The first nonzero pivot can be selected directly from w; no N-way guess is needed.

## 4. Integral metric processing and high-degree price

Supply a positive integral marked metric b on the ACTUAL Gamma_h. The determinant-free product-line theorem acquires at most N marked K-lines containing every tag with product_sigma b_sigma(Psi_h(z)_sigma)<2, on its primary completeness event. Apply (4) to every line and compare all nonzero outputs in the original Gram G. If one original minimum satisfies that product test, an original minimum is recovered. No proper full core, determinant gap or small section rank is required. The same conclusion holds for a fully paid metric bank, including the acquired hitting bank of a supplied two-PSD-generator cone.

The ordinary quantum dimension is nN, INDEPENDENT of h. The artificial degree n can be fixed, for example n=4, or otherwise chosen with its actual cost. The dictionary has N coordinates and total univariate degree h; evaluating tags and recording their coefficients has polynomial dependence on numerical h and original height. A cap z^tGz<=B gives |z_i|^2<=B(G^(-1))_ii, so written power heights are O(h) times polynomial original height. No all-degree polynomial or full symmetric tensor of size binom(N+h-1,h) is constructed. For numerical h of general quasipolynomial size, the module, original reader and ordinary-dimension quantum stage remain general quasipolynomial with a fixed polynomial exponent on original written height.

This removes an arithmetic compression and readout issue. It does not infer a successful integral metric from saturation or from angular concentration of a powered tag. In particular a coarse projective cover and an integral-metric product certificate remain different inputs. The actual whole-source module in (2) has no hidden index gain.

## 5. A classically recognizable dense-word passing control

For N>=2, consider inputs whose original Gram is exactly

    G=(N b+delta) I-b s s^t,
    s in {+1,-1}^N,       0<delta<b,                            (5)

with written rational b,delta. These data are acquired and verified from the Gram: b=|G_12|, choose s_1=1, set s_j=-G_1j/b for j>1, recover delta=G_11-(N-1)b, and test every displayed equality and sign. No minimum word is supplied. For a sign-adjusted integer vector z, its original energy is

    b [N sum_i z_i^2-(sum_i z_i)^2]+delta sum_i z_i^2.

If z is nonconstant, the bracket is sum_(i<j)(z_i-z_j)^2>=N-1: the nonempty set of least coordinates has at least N-1 pairs with the remaining coordinates, each with difference at least one. A nonzero nonconstant vector therefore costs at least b(N-1)+delta>Ndelta. Constant vectors have energy Ndelta times an integer square. Thus the complete nonzero minimum is +/-s, of grade Ndelta.

Because h is odd, Psi_h(s)=s. Let U=[s,e_2,...,e_N], which is integral unimodular since s_1=1, and acquire the two integral PSD forms

    A(z)=z_1^2,
    B_0(z)=sum_(j=2,...,N)(z_j-s_j z_1)^2.                     (6)

Their sum is positive unimodular and gives Psi_h(s) norm one at every complex place. The actual integral weight lattice of uA+vB_0 is Z^2: a j>1 diagonal entry gives v integral, and the first diagonal then gives u integral. Its positive integer hull has the single vertex (1,1). Thus the two-cone metric bank and the grouped-line reader pass for this entire recognized family at every odd numerical degree and every written height.

For b=2,delta=1, (5) is primitive integral and has absolute minimum N, while the minimum vector is dense. This is NOT a linear NORMALIZED-minimum family: det G=delta(delta+Nb)^(N-1), so the normalized minimum is Ndelta/[delta(delta+Nb)^(N-1)]^(1/N), bounded by2 for 0<delta<b and tending to1/2 in the example. Recognition of (5) already gives s classically. Accordingly this is an explicit all-height passing control, not new generic SVP coverage or evidence that quantum processing is necessary on this family.

## 6. Prior scope

Hashes of the product-line and integer-hull sources below identify their historical reviewed precursors; the linked public counterparts include publication metadata.

[Code Separated Tensor Blocks And Original Energy Capture](CODE_SEPARATED_TENSOR_BLOCKS_AND_ORIGINAL_ENERGY_CAPTURE.md), SHA256 f58079ac00a162b63733868c5450b6e51fbbe115beba03bb4a81db5ee089cae8, was freshly read in full. Its Section3 already gives the odd coordinate-repetition TUPLE reader and distinguishes coordinate features, physical projections and their actual arithmetic modules. The present projective ratios reuse that root mechanism. Its examples with a proper overchart coordinate lattice do not assert (2), which explicitly uses a full actual source basis.

The direct marked-line processor is [Product Small Marked Lines And Direct Original Word Recovery](PRODUCT_SMALL_MARKED_LINES_AND_DIRECT_ORIGINAL_WORD_RECOVERY.md), SHA256 ebe1c15028d5c5d75906e6ec7fa69e83837ceb4b0067ff9bbde9146cfb06e40e, retained author FULL with independent FULL passes. The exact two-cone hitting bank is [Two Weight Integer Hulls Hit Every Product Small Tag](TWO_WEIGHT_INTEGER_HULLS_HIT_EVERY_PRODUCT_SMALL_TAG.md), SHA256 1818d585ed636e40bac607cef344ea661a85488bf7bdca3e3c9491d52c6b07b0, freshly FULL-reviewed with its operative integer-hull source. Their quantum and arithmetic contracts retain their precise review scope. This note supplies neither a universal successful cone family nor a finite-shell oracle, and changes no frozen predecessor.
