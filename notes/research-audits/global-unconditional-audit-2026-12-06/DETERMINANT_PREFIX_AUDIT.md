# Full-ring determinant prices on prefixes

The integral bulk-price theorem already excludes low-dimensional projected certificates. This follow-up instead tests all n coordinates of a ring-valued determinant. It gives a valid polynomial-bit sufficient bound; it does not establish a global optimizer.

## Exact affine reading

For Gamma={(x,y):y=Hx mod QR}, fix a nonzero anchor v=(v1,v2), and write zv=(v2-H*v1)/Q. For p dividing Q, the first-track prefix x=x0 modulo p is (x0,H*x0)+p Gamma_H(Q/p). Its determinant against v ranges over exactly

    Q[-zv*x0+J],       J=(v1,p*zv).

The increments from (p,pH) and (0,Q) are -pQ*zv and Q*v1. In particular the difference ideal is not pQ*(v1,zv). A same-field-line word exists precisely when zv*x0 belongs to J, which ideal HNF tests exactly.

Put I=(v1,p*zv,zv*x0), and hv=v1*conj(v1)+v2*conj(v2). A nonzero determinant d belongs to QI. At every embedding,

    |d_sigma|^2 <= hv_sigma (|w1_sigma|^2+|w2_sigma|^2).

Averaging and applying AM–GM proves

    q(w) >= Q^2 N(I)^(2/n) / N(hv)^(1/n).

At rational cutoff B the strict test is Q^(2n) N(I)^2 > B^n N(hv), evaluated exactly after clearing denominators. Ideal arithmetic and resultant computations have polynomial bit cost. This prices unsuccessful tests too. Using q(v) instead of the geometric mean of hv gives a weaker bound.

This test excludes only the nonzero-determinant part. Rejecting the whole branch additionally requires zero absent from the exact coset, or a separate same-line energy certificate. The containing ideal norm is not the exact affine determinant price. If v1 is a unit modulo pR, every prefix has a same-line word: take c*v1=x0 modulo pR and use cv. Determinant-only exclusion cannot remove those complete branches.

## Predeclared mixed fixture

The [protocol](DETERMINANT_PREFIX_PROTOCOL.md) fixes the existing degree-eight mixed graph, whose folded slope in increasing powers is

    H=(15,12,0,12,4,12,12,10), Q=16.

Exact graph-ball enumeration returns zero and sixteen signed words through energy 28. The replay evaluates all sixteen shortest anchors against all 256 binary first-track prefixes. These anchors form **one scalar orbit**, so all sixteen copies give the same ideals and prices. There are 256 distinct prefix tests repeated sixteen times, not sixteen independent anchor choices. Supplying an actual minimum makes this a favorable oracle benchmark, not an acquisition success.

For one explicit anchor,

    v1=(0,-2,-1,-2,0,2,1,0),
    v2=(0,0,1,2,0,0,3,0),
    zv=(-2,1,3,5,5,0,1,2),
    hv=(28,8,0,4,0,-4,0,-8),
    N(hv)=132705746944.

The norm histogram over 256 prefixes is {1:128, 2:64, 4:32, 8:16, 16:16}. Exactly sixteen determinant cosets contain zero. **No nonzero-determinant part is rejected.** The sufficient prices range from approximately 10.4203 to 20.8405, below the optimal incumbent 28. Thus every prefix survives the test. Binary first-track prefixes differ from the bulk-price note's binary carry labels; their counts must not be equated.

## Independent verification and correction

The [GP replay](../../../code/research-audits/global-unconditional-audit-2026-12-06/check_determinant_prefix.gp) uses exact graph-ball enumeration, explicit coefficient conjugation, ideals and integer comparisons. It checks hv's constant coefficient against physical energy. That check caught and corrected an initial substitution-based conjugation error before any apparent success was accepted. The erroneous profile is not evidence.

The root independently verified the displayed anchor using separate Python/SymPy negacyclic multiplication, coefficient conjugation, symbolic resultant, HNF of the concatenated multiplication matrices for v1, 2*zv and zv*x0, and inverse-HNF membership. All 256 prefixes reproduced the exact histogram, sixteen zero cosets and zero rejections without sharing the GP conjugation helper.

Run from the repository root:

    gp -q -f research-audits/global-unconditional-audit-2026-12-06/check_determinant_prefix.gp

The [recorded output](../../../code/research-audits/global-unconditional-audit-2026-12-06/determinant_prefix_results.txt) reports all 4,096 evaluations, including their redundant scalar-orbit copies. No quantum routine was run.

## Remaining global operation

This is a full-dimensional coupled invariant, but its norm relaxation drops the affine coset and most embedding information. Exact minimization of av(|d|^2/hv) in that coset would be stronger; it is an arbitrary-metric unary affine lattice problem whose general quasipolynomial price remains unproved. Its integral lifts and same-line alternatives also require pricing.

An improved algorithm must retain more global arithmetic information without assuming that unsolved optimizer as a free subroutine. This test proves no uniform surviving-branch bound and does not establish the original global result.
