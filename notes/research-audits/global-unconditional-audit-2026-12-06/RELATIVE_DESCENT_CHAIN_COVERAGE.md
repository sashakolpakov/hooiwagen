# Intrinsic coverage of relative-denominator descent chains

The [relative-denominator descent test](../dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md) is a sufficient reduction to a smaller exact SVP problem. Its denominator bound also limits the rank-one classes reachable by a **complete chain** of such reductions. Optimizing every scalar chart does not remove this limitation.

Let `n` be dyadic. Consider any chain of passing tests at degrees

    d_0=n > d_1 > ... > d_k=m.

Allow a different scalar field chart and inherited metric at each step. Every step must satisfy the stated test, including

    log_2 N_{d_i}(A_i) <= delta_i d_i/(4 d_{i+1}),   delta_i<=1.

Then the original ordinary ideal class has the form

    [L] = [U R_n] [A]^{-1},

where `U` is a fractional ideal of `R_m`, `A` is an integral ideal of `R_n`, and

    log_2 N_n(A) <= n/(2m).

Consequently the number of original ordinary ideal classes that admit any such chain ending at `m` is at most

    4 h_m 2^(n/m),

where `h_m` is the full class number of the smaller field. In particular, a proportion

    exp(-n log(n)/4 + O(n) + O(m_0 log(2m_0)))

or less of the unitary classes can admit any chain ending at a dyadic `m<=m_0`. For `m_0=polylog(n)`, this proportion tends to zero much faster than exponentially in `n`.

## Composing the ideal corrections

In rank one a chosen field chart represents the current lattice by a fractional ideal `I_i`. The child is `I_{i+1}=I_i intersect K_{d_{i+1}}`, and its extension is contained in `I_i`. Invertibility of fractional ideals gives the exact identity

    A_i = Ann(I_i / I_{i+1}R_{d_i})
        = (I_{i+1}R_{d_i}) I_i^{-1}.

Thus `[I_i]=[I_{i+1}R_{d_i}][A_i]^{-1}`. A different scalar chart multiplies the ideal by a principal fractional ideal and changes none of these ordinary class identities. Composing the steps and extending to `R_n` gives an integral correction

    A = product_i A_i R_n.

Extension multiplies logarithmic norm by `n/d_i`, so

    log_2 N_n(A)
      <= (n/4) sum_i 1/d_{i+1}
      <= n/(2m).

The last inequality uses strict descent through powers of two: the reciprocals are bounded by `1/m,1/(2m),1/(4m),...`. Allowing arbitrarily many choices of charts or chains does not multiply the count again; all their resulting classes already lie in this one set of small ideal corrections of extended base classes.

## Counting all possible corrections

Let `a_n(X)` count integral ideals of `R_n` of absolute norm at most `X`. The elementary Rankin estimate at `s=2` is

    a_n(X) <= X^2 zeta_{K_n}(2) < 4 X^2.

Here is an elementary uniform bound for the last inequality, for every dyadic `n>=2`. The factor at two is `4/3`. At an odd rational prime `p`, let `f` be its residue degree. There are `n/f` primes above it, and `p^f>=2n+1`, because the residue field contains a primitive `2n`th root of unity. Thus

    log(odd Euler product)
      <= [1-(2n+1)^(-2)]^(-1) * n sum_{p odd} p^(-2f)/f.

For `p<=2n`, there are at most `2n` terms and each `p^(-2f)/f` is at most `(2n+1)^(-2)`. Their contribution after multiplication by `n` is less than `1/2`. For `p>2n`, comparison with all integers gives a contribution at most `n sum_{k>2n} k^(-2)<=1/2`. Therefore

    zeta_{K_n}(2) < (4/3) exp(25/24) < 4.

The case `n=1` also has `zeta_Q(2)<4`, directly.

With `X=2^{n/(2m)}`, this bounds the correction count by

    4 * 2^(n/m).

There are at most `h_m` extended base classes. Standard Minkowski representatives have norm at most `exp(O(m log(2m)))`; applying the same Rankin estimate downstairs gives `h_m<=exp(O(m log(2m)))`. For several permitted terminal degrees, a concrete bound is `4 sum_{m<=m_0, m dyadic} h_m 2^(n/m)`. There are at most `1+log_2(n)` terms, giving the asserted asymptotic bound.

The repository's [relative class count](../../IDEAL_CLASS_MINIMUM.md) gives at least

    n^{n/4} exp(-O(n))

ordinary classes represented by unitary ideals `J/bar(J)`. Dividing the preceding coverage bound by this count proves the stated proportion. Such unitary classes have polynomial-bit canonical unimodular representatives. The failure is therefore not confined to enormous written presentations.

## Scope

This is a bound on complete chains using the **specific denominator inequality** of the new descent test. It remains valid if the metric comparison and the additional generator-count condition are ignored, since ignoring them can only enlarge coverage. It is thus intrinsic to ideal classes and cannot be repaired merely by searching more scalar charts for this test.

The result does not assert failure of every one-step descent to every proper field. In particular, no estimate for the intersection of extended near-half-degree classes with the unitary subgroup is needed here. The conclusion concerns chains ending at a specified small degree, where generic exact SVP would give quasipolynomial time.

The bound does not cover other transformations, different energy inequalities, global class algorithms, or methods that handle a large-degree residual problem directly. It is not a lower bound on the original SVP task. The [profile-allocation construction](../dyadic-single-row/SHORTEST_PROFILE_ALLOCATION_DENSITY.md) remains a genuine positive family: its supplied lower-field structure can permit exact batch selection despite exponentially sparse independent local allocations. What fails is a uniform claim that every input can reach such a small base through these denominator tests.

The chain identity and class-count argument were independently checked by the root and proof-audit agents. The root supplied the uniform Dedekind-zeta bound, independently checked here. The [normal-form computation audit](RELATIVE_DESCENT_COMPUTATION_AUDIT.md) verifies that this coverage issue is distinct from implementing the descent test itself.
