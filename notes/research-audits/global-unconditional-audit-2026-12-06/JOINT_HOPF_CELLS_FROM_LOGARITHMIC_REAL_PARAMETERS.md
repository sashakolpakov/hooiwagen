# Joint Hopf cells from logarithmically many real parameters

Alexander Kolpakov — Advent 2026

Research note, 10 December 2026. This is a compression lemma for the compact pair reader, not a general source-coverage theorem. It enumerates only joint cells realized by a written parameter family, with arbitrary original coefficient heights. It does not enumerate the Cartesian product of per-place menus. No mathematical program, numerical experiment, test, or build was run.

## 1. The data and the coverage hypothesis

Use the weighted unary source (I,alpha), degree n, automorphism sigma, and weighted pair coordinates from [COMPACT_HOPF_CENTERS_AND_ORIGINAL_SHORTEST_WORDS.md](COMPACT_HOPF_CENTERS_AND_ORIGINAL_SHORTEST_WORDS.md). Let t=(t_1,...,t_k) be real parameters in a written semialgebraic domain D. Give a pair

    (A(t),B(t)) in K(t_1,...,t_k)^2.                        (1)

The domain formula has rational coefficients or coefficients in the same written ordered real field K^+. It may not silently introduce an additional coefficient field. Every written rational-chart denominator, after any declared cancellation, must be nonzero at every complex embedding throughout its permitted domain. Removable denominator zeros require cancellation or a separate chart before this hypothesis is used. At every retained parameter require that A and B are not simultaneously zero at any complex embedding. Several charts, including charts needed at removable poles or at infinity, are allowed and charged separately. Parameters can be unbounded, irrational, or restricted to lower-dimensional components.

The model projective line at nu is

    [sqrt(nu(sigma alpha))*nu A(t),
     sqrt(nu(alpha))*nu B(t)] in CP^1.                      (2)

Suppose there is an original shortest word x and some permitted t such that, at every complex place, the sine of the angle between (2) and the weighted original pair (sigma x,x) is at most 1/(64n). No such t or x is supplied. Exact containment of all the original pair lines in (2) is a special case.

The theorem below processes the entire written family at once. The remaining source question is to acquire one or a strict-quasipolynomial portfolio of these families from the original Gram with this coverage property.

Let d bound the expanded degrees after clearing the denominators described below, let S_0 count the domain polynomials, and let beta include their written coefficient lengths and those of the source. For polynomial d,S_0 and k=O(log n), the entire joint search has strict quasipolynomial dimension cost and a fixed polynomial exponent on beta.

## 2. Compact Hopf coordinates and a uniform rational mesh

For a complex pair (a,b), define

    h(a,b)=(2 Re(a bar(b)), 2 Im(a bar(b)), |a|^2-|b|^2)
                / (|a|^2+|b|^2).

It belongs to S^2. For two projective lines their Hopf vectors satisfy

    ||h-h'||=2 sin(angle).                                 (3)

Apply this to (2). Each of the 3n/2 real coordinates of the resulting joint vector lies in [-1,1], independently of the heights and imbalance of A, B, alpha, or the original ideal.

Set kappa=1/(1024n). Partition [-1,1] at integer multiples of kappa, with explicit endpoint cells and a deterministic side on equality. There are O(n) breaks per coordinate, and O(n^2) comparisons in total. For each joint cell actually attained by the model, take the three rational midpoints w=(w_1,w_2,w_3) at each place.

Here is an explicit rational projective representative for each such three-coordinate cell. If w_3>=0, take

    v=(1,(w_1-i w_2)/(1+w_3)).

If w_3<0, take

    v=((w_1+i w_2)/(1-w_3),1).                              (4)

The denominators have absolute value at least one. If h is any unit Hopf vector in that cell, ||w-h||<=sqrt(3)kappa/2. In the selected chart the corresponding denominator for h is at least 1-kappa/2>1/2. The change of its complex chart coordinate is at most three times ||w-h||. The map z->h(1,z), or z->h(z,1), has chordal Lipschitz constant at most two. Thus

    ||h(v)-h||<=6||w-h||<6kappa<1/(128n).                  (5)

The same reasoning holds for a cell reduced to a boundary point; its midpoint is that point. The entries of (4) have O(log n) bits. No square root or normalization of w is required.

For a covered first, its Hopf vector is within 1/(32n) of a model vector by (3). Equations (3)-(5) give sine angle less than

    (1/(32n)+1/(128n))/2 = 5/(256n)<1/(16n)

from the chosen rational center. Therefore that joint cell supplies a successful datum for the compact pair reader. Extra cells and their false centers are harmless original-word trials.

## 3. The weighted comparisons need no exponential field extension

It would be incorrect to adjoin all independent square roots of conjugate weights and silently treat the resulting field as polynomial degree. They can instead be removed from every comparison.

First clear the two denominators in (1) by a common nonzero field scalar. For A=P_A/Q_A and B=P_B/Q_B, replace the pair by (P_A Q_B,P_B Q_A). This preserves every projective line. Add the conditions |nu Q_A|^2>0 and |nu Q_B|^2>0 to the domain at every place. Expanded degrees and coefficient heights are charged. We now have a polynomial pair.

At one embedding write

    a=nu(sigma alpha)>0, b=nu(alpha)>0,
    U=|nu A|^2, V=|nu B|^2,
    R=Re(nu A overline(nu B)), J=Im(nu A overline(nu B)),
    P=aU+bV>0.

All a,b and the real polynomial coefficients of U,V,R,J lie in one written copy of the real cyclotomic field K^+. For imaginary parts, write (A-bar(A))/(2i) in K^+ and include the known sign of nu(i)/i. Galois conjugation preserves this common field; a separate coefficient field is not introduced for each place.

The Hopf coordinates are

    h_1=2sqrt(ab) R/P,
    h_2=2sqrt(ab) J/P,
    h_3=(aU-bV)/P.                                        (6)

For a rational grid break r, the sign of h_1-r is determined exactly by signs of R and

    Q_r=4ab R^2-r^2 P^2.                                 (7)

Indeed if r=0 it is the sign of R; if R=0 it is minus the sign of r; if R and r have opposite signs it is the sign of R; if they have the same nonzero sign it is sign(R)*sign(Q_r). The equality cases are included. The same rule with J handles h_2-r. The sign of h_3-r is simply the sign of

    aU-bV-rP.                                             (8)

The family of real polynomials consists of these comparisons, P, the denominator conditions, and the domain formula. If A,B have degree at most d, their new degrees are at most 4d apart from the stated domain degrees. There are S_0+O(n^2) polynomials. All coefficients have polynomial written bit size in the original data.

Thus all weighted Hopf grid decisions are exact polynomial sign decisions over a single degree-n/2 real field. The square roots in (6) have disappeared from the sign family.

## 4. Enumerating only the joint cells

Use a primitive real generator theta of K^+, for example zeta+zeta^-1, and a rational isolating interval selecting its physical embedding. Express the coefficient field elements in its power basis. One may implement real sign determination directly over this ordered field. Equivalently, add one real variable for theta, its minimal polynomial, and its isolating interval, giving k+1 real variables and polynomial degree O(n+d). No independent conjugate-root variables are needed.

Apply singly exponential real sign-condition sampling to the full comparison family. Retain only sign conditions satisfying the original domain, all nonzero-denominator and P>0 conditions, and the fixed theta interval. Convert each resulting sign condition into its joint cell label using the rule after (7), and deduplicate. Include zero signs, so isolated parameters and boundary hits are not lost. The algorithm may inspect infeasible sign descriptions internally; its full sign-determination bound already charges them. No oracle for emptiness or an uncharged parameter mesh is assumed. A precise reference is [Basu's survey, Theorem 2.15](https://www.math.purdue.edu/~sbasu/raag_survey2011_final.pdf#page=11), which enumerates samples and their signs on every realizable component.

There is also a direct implementation of the bit bound that needs no representation of those sample points. Insert the comparison polynomials successively. For each retained realizable sign prefix try its three possible extensions, including equality, and decide nonemptiness with the original domain by one-block existential real quantifier elimination. Theorem 2.18 of the same survey gives the singly exponential operation bound and an intermediate integer bit bound linear in the coefficient bit length times degree to O(k). The number of realizable prefixes at every stage is bounded by the singly exponential sign-condition bound; restriction to the domain only decreases this count. Thus the number and cost of all these paid emptiness decisions together have the same form (9). This is an explicit algorithm, not an emptiness oracle assumption.

The number of retained joint cells and the arithmetic/bit cost are bounded by

    [2+(S_0+n^2)(n+d)]^O(k+2) poly(beta),                  (9)

with a fixed exponent on coefficient heights. This is the standard singly exponential sign-condition interface also used in REAL_PARAMETER_FAMILIES_NEAR_AN_ORIGINAL_SHORTEST_WORD.md, with the above explicit bit-cost implementation. Dense polynomial expansion, the common real field, and the extra primitive-element variable are included in (9).

For each retained label, construct the n/2 rational local centers (4), then call the compact pair reader. Its metric uses original weights and actual Gamma, and its final section solve uses the original q. Every false label and recognized filtration failure is charged. When k=O(log n), d,S_0 are polynomial in n, the fixed field of sigma has degree O(log^2 n), and the number of charts is strict quasipolynomial, the total remains

    2^O(log^2 n) poly(beta).

The numerical coefficient heights may be arbitrarily large. They affect the fixed polynomial factor, not the cell count: the image was gridded inside the fixed compact cube [-1,1]^(3n/2). No prior input-height compression is necessary for this point.

## 5. What the compression does and does not prove

A one-parameter polynomial pair can have full K-coefficient span, and its joint image can have a large affine span in the embedding coordinates. Neither span is a cost parameter in (9). What matters is the number of real parameters and the expanded degree. Repeated angles in a Hopf or suspension construction can share parameters, provided their rational parametrizations and resulting degrees are paid; k independently free angles require their actual parameter count.

The lemma therefore supplies a precise way to process a compact geometric description across all embeddings without expanding all independent local choices. It also handles a bounded projective approximation to the actual minimum pair, not just exact containment in an algebraic curve. It is stronger in this respect than a fixed small-subfield condition and avoids the absolute-height range of a ratio coordinate.

It does not show that a general input admits a source-acquired logarithmic-parameter family with the stated coverage. A family depending on the unknown first is not an acquired family. Nor does a small combinatorial triangulation, a compact circuit with uncontrolled degree, or one independent local parameter per site satisfy (9) automatically. The actual target for further construction is now explicit: an input-derived small-real-parameter model of the weighted Hopf pair of at least one first, or another representation that permits an equally priced joint traversal.

## Sources and verification scope

- [COMPACT_HOPF_CENTERS_AND_ORIGINAL_SHORTEST_WORDS.md](COMPACT_HOPF_CENTERS_AND_ORIGINAL_SHORTEST_WORDS.md): actual pair lattice, determinant-one patch metric, rational invariant rounding, and exact original-word reader.
- [physical real-parameter families](https://github.com/sashakolpakov/hooiwagen/blob/426aa14ccdfdc2300488c40e24244f8e6e0aa6da/research-audits/dyadic-single-row/REAL_PARAMETER_FAMILIES_NEAR_AN_ORIGINAL_SHORTEST_WORD.md): physical-image sign grids and the paid singly exponential real sign-condition interface. The present compact target and radical-free weighted comparisons are additional.
- [Hopf and suspension cells](HOPF_SUSPENSION_CELLS_AND_ORIGINAL_AFFINE_LABEL_READOUT.md): Hopf chordal identity, suspension error bookkeeping, and distinction between compact representation and an acquired minimum cover.
- [projection-aware Hopf batching](PROJECTION_AWARE_HOPF_BATCHING_AND_AFFINE_OFFSET_SCOPE.md): complete-fiber geometric batching, with different arithmetic requirements from this compact pair approach.

This derivation and its reviews used static source inspection and analytical checking. No mathematical program, numerical experiment, test or build was run.

