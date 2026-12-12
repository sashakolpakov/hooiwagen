# A bounded menu of genuine lower-field affine subproblems

The [audited ratio-to-sum theorem](../../../RATIO_TO_SUM_FILTER_ACQUISITION.md) supplies the acquisition step originally sought in this research cycle on its centered random-filter ensemble. This note makes the field-degree reduction explicit. It does not extend the guarantee to arbitrary metrics.

Let K=Q(zeta_(2n)), n>=4 dyadic, tau(zeta)=-zeta, and E=K^tau=Q(zeta^2), of degree n/2. From the marked input the scalar-recovery stage knows V=hR, with unknown totally positive h. Its rank-128 interpolation call supplies at most 127 candidate ratios y, including h/tau(h) on the good event.

For each candidate form W=(1+1/y)V. Compute W_E=W intersect E by rational/integer linear algebra and reject the candidate unless W_E R=W. This is a test on explicit ideal bases, not a test on a supplied generator. On the true branch z=h+tau(h) belongs to E and W=zR, hence W_E=z O_E and the extension test passes.

The coefficient metric of E is the restriction of the normalized coefficient metric of K. For z in E, its normalized trace moments and geometric mean are identical in the two fields. Also

    N_K(W) = N_E(W_E)^2,
    N_K(W)^(1/n) = N_E(W_E)^(2/n).

Consequently the arbitrary-center decoder in the primary theorem can be run on W_E at degree n/2 with the same normalized radius and rational center. The alternative positive-generator trace list can likewise be run over E. Every candidate returned by a child is checked for reality, positivity, its principal ideal, and the original identities; one obtains h=z/(1+1/y) on the true branch.

The decoder searches an affine ball around a positive scalar center. The desired z need not be the shortest nonzero vector of W_E. No child-first-shell assumption enters coverage. Once h is acquired, prescribed-generator recovery and the measured primal/dual enumeration bound return every physical minimum. The result therefore supplies a bounded-cost collection of lower-field problems that is sufficient for the original optimization on this distribution, rather than merely projecting a known minimum.

All 127 candidate branches, failed extension tests, child calls and physical verifications have quasipolynomial cost, with polynomial input-bit dependence. Fixed-rank filtration and decoder failure probabilities are handled by the already audited retry rule. The finite test panel checks sufficient inequalities in a supplied chart; it did not execute this hidden-input acquisition. [Frozen 80-case panel](pure-filter-ratio-panel/README.md)

The same scalar step can be used after the pairing-ideal menus for arbitrary binary modules or bounded-modulus rank-one ideals. Their final physical searches use the separate [module certificate](FILTER_MODULE_EXTENSION_AUDIT.md). It is the scalar field in the acquisition call that halves; this is not a uniform reduction of arbitrary fixed-rank SVP to easier children.
