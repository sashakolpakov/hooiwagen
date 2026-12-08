# Centered coded covectors and the price of cap prediction

This analytic note refines the literal Reed–Solomon reading construction in [CODED_PRIMITIVE_DUAL_FRAMES.md](../../CODED_PRIMITIVE_DUAL_FRAMES.md). It gives two input-computable choices of shorter representatives for exactly the same coded symbols. First-frame coefficient centering preserves the original two-bank generation property and is within a factor 5/3 of the best representative in that specified coset. A further nearest-plane step has a better uniform absolute norm bound; it retains the original full generator bank separately. Neither operation establishes sufficient decoding agreement. No executable import, arithmetic probe, fixture, experiment or historical verification was performed.

The underlying code, decoding, soft-list optimization, folded-window selection and conditioning interfaces are prior results. In particular [CODED_AFFINE_TOWER_READINGS.md](../../CODED_AFFINE_TOWER_READINGS.md) already optimizes weights of supplied cap-derived lists and affine windows, prices joint moments, and provides a missed-mass correction with explicit remaining degree/mass hypotheses. The coefficient centering below is elementary; the contribution here is its precise preservation and metric guarantee, together with an audit of the original lift's projected-cap behavior.

## Setup: the existing tight pair

Let the physical lattice have integer coordinates Z^d and positive rational Gram G. Write A for the first square integral orbit-reading frame and use lambda and Lambda for its tight bounds:

    lambda G <= A^T A <= Lambda G,  Lambda/lambda=25/9.       (1)

Thus its dual covariance H=A G^(-1) A^T satisfies `lambda I<=H<=Lambda I`. The second frame in the prior construction is

    B_0=(k I+C_0) A,  k=4d,

where C_0 is rational, equivariant under the signed shifts in the A coordinates, and has entries of absolute value at most 1/2. The rows of A and B_0 jointly generate the entire integral dual lattice. Set F to be the integer row lattice of A; it need not be the full dual.

For N coded positions, including the d systematic positions, choose the prior prime ell>N with ell not dividing det A. A square parity bank's required matrix M over F_ell is invertible: it evaluates a degree-<d polynomial at another d distinct nodes. It commutes with the appropriate signed shift. Choose an integral equivariant W with

    W = M-C_0 modulo ell.

The reduction of C_0 is valid because its denominator divides det A. The old parity bank is `(ell k I+C_0+W) A`. One-coordinate twiddles convert its residues to the prescribed RS symbols. They are fixed permutations of the symbol alphabet and play no role in the following norm comparisons.

The inherited prime budget is already independent of original coefficient height. The earlier [primitive paired-frame setup](../../PRIMITIVE_PAIRED_FRAMES.md) first takes its cap-preserving canonical filtration prefix and explicitly proves

    I=|det A| <= (Lambda U)^(d/2),  Lambda U=poly(d),

where U is its occupied incumbent. Thus `log I=O(d log d)` and the first-frame digit bound `H_A<=ceil(sqrt(Lambda U))` is polynomial in d. The existing prime supplier makes ell polynomial in the dimension, the number of code sites, and these numerical budgets; it need not grow with original metric height. Accordingly the old folded-list cost `ell^(r(s-1))` preserves a fixed polynomial dependence on original input bits in its stated dimension/rank/window regime. This is an explicit recollection of an existing bound, not a new height-compression theorem. A new short-generator frame with only upper widths does not automatically have the tightness hypothesis (1).

## Positive repair: center in the correct coset

Put K_0=C_0+W. For each orbit seed row, subtract ell times an integer coefficient vector so that every resulting coefficient has absolute value at most ell/2. Generate the remaining rows by the signed rotations of these centered seeds. This handles half-interval ties equivariantly. The resulting rational matrix K_* still commutes with the signed shift and satisfies

    K_*=C_0+W-ell Z,  Z integral,  K_*=M modulo ell.

Define the new parity bank to be B_*=K_* A. Then:

* B_* is integral, because it differs from B_0 by an integer row combination of A.
* The rows of A and B_* generate exactly the same full integral dual as A and B_0.
* B_* gives exactly the old coded residues on every original integer word.
* B_* is nonsingular over Q: K_* reduces to M, A is invertible modulo ell, and B_* therefore reduces to the invertible matrix M A. The large `ell k I` term is unnecessary for this conclusion.

For a seed coefficient row c, its centered representative c_* minimizes ordinary Euclidean norm over c+ell Z^d. By (1), for every integer row z,

    ||c_* A||_(G^-1)^2
      <= Lambda ||c_*||_2^2
      <= Lambda ||c+ell z||_2^2
      <= (Lambda/lambda) ||(c+ell z) A||_(G^-1)^2.

Therefore each repaired covector has norm at most 5/3 times the minimum in its coset modulo ell F. This is NOT a claim about minimization modulo ell L*. Such a larger shift lattice is a different operation and can change the generation property modulo F.

All repaired rows have the numerical bound

    ||row(B_*)||_(G^-1) <= sqrt(Lambda d) ell/2.             (2)

Rational division and nearest-integer rounding compute the centers in polynomial written-bit work. Exact covariance calculations may then replace (2) by each actual row norm. No closest-vector oracle or integer-fiber oracle is used. The original first-frame bound and N still justify the same choice of ell; shortening the parity representatives requires no enlarged prime. This procedure changes only how the already specified residue maps are represented geometrically.

## Further repair using the acquired short dual vectors

The preparation in [TIGHT_ORBIT_READINGS.md](../../TIGHT_ORBIT_READINGS.md)
already acquires d independent integral dual rows v_i, with

    b=max_i ||v_i||_(G^-1),       b sqrt(U)<=d Phi_d^2.

Their integer span V need not be the full dual. Compute its exact rational
Gram--Schmidt rows v_i^*. For any centered parity seed a above, run
nearest-plane on a/ell in V and obtain v in V. Set a'=a-ell v. Then

    ||a'||_(G^-1)
       <=(ell/2) sqrt(sum_i ||v_i^*||_(G^-1)^2)
       <=ell sqrt(d) b/2,
    sqrt(U) ||a'||_(G^-1)<=ell d^(3/2) Phi_d^2/2.          (2a)

No closest-vector oracle or full dual basis is used. This is the same
standard nearest-plane estimate used by the earlier adaptive interval
completion, now applied to a coded residue coset.

Choose the lower-norm candidate between a and a' by exact rational
squared-norm comparison, once per orbit seed, and then rotate. This cannot
increase an individual row's cap interval width and guarantees (2a).
It does not assert monotonic improvement of every joint projected metric.
The rotations of v are integral dual rows, so every replacement is
unchanged modulo ell on original words. Each parity bank still reduces
to M A, hence remains nonsingular.

The new row need not lie in a+ell F. Consequently the old claim that A
and the replaced parity bank alone generate the full dual is not used.
Retain the original B_0 together with A as an uncoded full generating
bank. There are still N=(p_0+1)d coded positions; these extra d rows
do not count as additional RS sites. Original membership and full-dual
generation therefore remain exact. Reacquire all physical donor and cap
tables on the actual selected parity rows.

With the historical tight-frame scale, (2) gave the guaranteed cap width
5 ell d^3 Phi_d^2. Equation (2a) replaces it by
ell d^(3/2) Phi_d^2/2. The first frame itself also now has the separate
[improved rounding schedules](ORBIT_FRAME_STOCHASTIC_ROUNDING.md).
Neither comparison claims a measured speedup or a uniform decoding margin.
The new bound is an absolute covering guarantee; it is not a factor-5/3
approximation to the minimum in the larger coset modulo ell L*.

## Why the previous large shift gives no projected-cap prediction

This assertion uses the OLD tight frame (1). The newer full-input short-generator theorem alone supplies upper row bounds, not the lower covariance bound in (1).

For the old centered integer lift W, its entries have absolute value at most ell/2. Thus

    ||C_0+W||_op <= d(ell+1)/2,
    sigma_min(ell k I+C_0+W) >= 3d ell.

Every old parity-bank covariance consequently satisfies

    B_old G^(-1) B_old^T >= 9 d^2 ell^2 lambda I.            (3)

Suppose an origin-centered cap B contains a nonzero lattice word. Its A output is a nonzero integer vector, so `Lambda B>=1`, and hence `lambda B>=9/25`.

Choose any s<=d coordinates of ONE old parity bank and any prescribed residue tuple. Its centered integer representative t has squared Euclidean norm at most `s ell^2/4`. If H_s is that subbank's covariance, its minimum real lift energy is `t^T H_s^(-1) t`. Equation (3) gives

    q_quotient(t) <= s/(36 d^2 lambda)
                  <= [25s/(324d^2)] B < B.                (4)

Thus all F_ell^s residue windows pass this real-quotient-ball test, including every one-symbol window and every same-bank folded window of this size. Adding more old parity banks does not change this fact. It does not say that the residues have affordable ORIGINAL INTEGER lifts. Cross-bank constraints, conditioned affine energy, actual integer-fiber prices, and the centered repair above are outside this assertion. Neither (3) nor (4) is asserted for an arbitrary ill-conditioned first frame with only upper width guarantees.

## Exact rate accounting for the inherited interval lists

Write L_i for the d systematic symbol lists obtained from their symmetric integer cap intervals. Since ell exceeds twice the first-frame interval bound, each non-singleton such list has size at least three. In the old parity construction, the quotient-ball lists just analyzed are full, of size ell.

For product-of-list supports, the prior optimal soft-weight certificate is exactly

    sum_i 1/|L_i| > d-1,                                  (5)

where the sum now includes all N positions and the polynomial message degree is d-1. The N-d full parity positions contribute `(N-d)/ell<1`, regardless of how many parity banks were added. If m systematic lists are non-singletons, their contribution is at most `d-2m/3`. Consequently (5) requires

    2m/3 < 1+(N-d)/ell < 2,

so m<=2. If all d systematic lists have at least three symbols, this mechanism cannot pass for d>=3. This is the rate/alphabet cancellation for these inherited supports, not a limitation on other donor laws or jointly conditioned predictions.

In the original invariant source there is a sharper immediate consequence. A nonzero through-cap word has a nonzero A-output in some signed orbit lane. Rotating this word remains within the cap and carries that nonzero integer reading to every one of the lane's n positions. Thus at least n systematic interval lists are non-singletons. For field degree n>=4, the OLD shifted-bank interval certificate therefore cannot pass at any occupied invariant cap. This statement is restricted to that unconditioned interval model; it does not apply to oriented/conditioned sources, richer donor predictions, or the centered parity banks above.

Similarly, suppose one merely pins b systematic symbols and applies the existing shortening operation without reacquiring sharper physical supports. The remaining message dimension is d-b, the unpinned systematic lists still have size at least three, and each parity list is still full (up to symbol permutation). The reciprocal-list sum is at most

    (d-b)/3+(N-d)/ell < (d-b)/3+1.

It cannot exceed the new polynomial degree `d-b-1` unless d-b<=2. Naively enumerating all pinned symbols can therefore require at least d-2 pins, with at least `3^(d-2)` branches when every pinned list has at least three symbols. This does not bound a procedure that recomputes the true conditioned cap or correlates different pin choices.

## What a positive next step must supply

The repaired covectors are genuinely acquired and strictly avoid the artificial large-shift loss. The exact code, full integral dual generation, and priced decoder remain available. Compute each corrected row's exact cap interval and reduce it to a symbol list. Formula (5) is then a complete acceptance criterion for the product-support soft-weight method, with its earlier margin and decoding costs. For example a common corrected interval width w supplies the sufficient inequality `N>(d-1)(2 floor(w)+1)`. This inequality is testable, but no uniform bound making it true follows from (2).

For that common-width sufficient test the decoding margin is automatically priced. Put L=2 floor(w)+1. Integer strictness gives `N/L-(d-1)>=1/L`, hence

    sqrt(N/L)-sqrt(d-1)
      >= 1/[L (sqrt(N/L)+sqrt(d-1))].

For numerical polynomial N,L this is inverse polynomial. Positivity of the variable-list sum in (5) alone need not have this margin; its decoder cost must still be charged.

A further sufficient operation must acquire sharper ORIGINAL-fiber information, useful jointly conditioned supports, or a compact full-support correction whose contribution to the existing agreement/missed-mass criterion is proved. Native membership, scalar upper widths, and reduced coding rate alone do not establish that contribution. No general obstruction to such an operation follows from this note.

## Review status

The later short-dual nearest-plane refinement was independently checked
by both agents before integration. Root and the proof auditor then
completed saved-text reviews of the addition and the revised primary
constructor, including the retained uncoded bank and site accounting.

Root and the independent proof auditor completed full saved-text reviews, including the centered-lift 5/3 proof, preservation and reduction formulas, the inherited index/alphabet credit, the old-shift covariance/full-window bound, reciprocal-list counting, unchanged-list shortening, and the common-width decoding margin. All passed. Root and the auditor also independently checked the invariant-lane strengthening above. At root's request the constructor in CODED_PRIMITIVE_DUAL_FRAMES.md was updated to use the centered banks, retaining its downstream theorems and requiring acquisition of new physical donor tables. No pinned theorem, executable source, frozen experiment or historical result was changed.
