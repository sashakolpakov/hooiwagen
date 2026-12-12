# Audit of the stronger all-chart, all-cut class bound

The new final section of [relative-denominator descent](../dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md) correctly strengthens the earlier complete-chain coverage result. Its class-image assertion does apply to the unitary subgroup; the required argument is explicit below.

Write `C_n=Cl(K_n)`, let `j` be complex conjugation, and let `tau` fix the standard degree-`n/2` field. Weber's odd-class-number theorem gives odd order for every class group used here. Extension from a quadratic subfield is injective, since norm after extension is squaring. Conversely, if a class `x` is fixed by the quadratic involution, then `x²=ext(Nx)`; unique division by two in the odd-order group shows that `x` is extended.

For `H_n=(1-j)C_n`, this proves `|H_n|=h_minus(n)`. If `x` belongs to `H_n` and is fixed by `tau`, then `N_tau x` belongs to `H_(n/2)`, because norm commutes with `1-j`. Taking its unique half downstairs and extending proves

    (H_n)^tau = ext(H_(n/2)),
    |(1-tau)H_n| = h_minus(n)/h_minus(n/2).

This verifies the specific subgroup restriction that the previous chain proof deliberately did not use. The earlier [asymmetric cofactor proof](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor) contains the same argument, so its count transfers legitimately.

For any proper standard cut, every extended child class is fixed by this **same** `tau`. At a passing rank-one cut to degree `m`, the correction ideal `D` is integral, satisfies

    (1-tau)[D] = -(1-tau)[I],
    N(D) <= 2^(n/(4m)) <= 2^(n/4).

Thus all cuts, all scalar charts, and all possible terminal degrees share one universe of correction ideals. There is no union factor for the number of cuts. Every image class has equally many preimages in `H_n`. The uniform bound `zeta_K(2)<4`, proved in the [chain note](RELATIVE_DESCENT_CHAIN_COVERAGE.md), gives fewer than `4*2^(n/2)` possible corrections. The fraction of unitary classes admitting **any** passing proper standard cut is therefore at most

    min(1, 4*2^(n/2)*h_minus(n/2)/h_minus(n)).

The exact stored relative class numbers give nontrivial bounds starting at degree 512. Direct integer comparisons here independently verify the fraction is at most `2^-43`, `2^-216`, `2^-689`, and `2^-1891` at degrees 512, 1024, 2048, and 4096 respectively. These comparisons reuse the already independently checked class-number artifacts; no new large resultant computation is needed.

For the asymptotic index statement, the previously proved small-ideal count `#{D:N(D)<=X}<=X exp(O(n))`, valid through `X<=n^(n/2)`, and the image size `n^(n/8)exp(O(n))` show that, outside an exponentially small fraction of `H_n`, every correction reaching any proper standard child has norm at least `n^(n/8)exp(-O(n))`. This concerns the stated descent mechanism and does not exclude other class-aware algorithms.
