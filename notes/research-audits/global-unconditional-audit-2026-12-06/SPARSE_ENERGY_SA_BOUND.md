# A uniform SA bound in the numerical energy

**Theorem.** In the [fixed signed-magnitude encoding](EXACT_ARITHMETIC_CERTIFICATE_QUESTION.md), every empty homogeneous graph threshold at integer energy `B>=1` has a Sherali–Adams refutation of degree at most `2B+4`. The bound is independent of coefficient height, modulus, and quotient bit count.

This holds for any rectangular integer matrix `A` and positive row moduli `Q_i`, with physical coordinates `(x,y)`, equations `y_i-(Ax)_i-Q_i k_i=0`, and energy `E=||x||²+||y||²`. Keep the original physical magnitude bound `C=floor(sqrt(B))` and quotient bounds `K_i=floor(C(1+sum_j |A_ij|)/Q_i)`. No dyadic, cyclotomic, square-matrix, or fixed-rank hypothesis is used. No extra arithmetic gates or redundant inequalities are added.

This is an unconditional bound in **numerical energy**, not the desired polylogarithmic bound in written size.

## Positional integrality uses constant degree

Let a conditional moment functional have nonnegative total mass `p`, nonnegative literal cylinders through degree two, and unsigned binary magnitude

    M = sum_{j=0}^{t-1} 2^j b_j.

Suppose `E[M]=c p` and `E[b_j M]=c E[b_j]` for every bit. Then either `p=0`, or `c` is an integer in `[0,2^t-1]` and all first and pair moments have its deterministic binary values. If the conditional expectation of `K-M` is also nonnegative, then `c<=K`.

At the highest remaining weight `w`, the lower weights sum to `w-1`. If `c<w`, cylinder positivity gives

    0 = E[b_top(M-c)] >= (w-c) E[b_top],

forcing `E[b_top]=0`. If `c>w-1`, it gives

    0 = E[(1-b_top)(M-c)] <= (w-1-c) E[1-b_top],

forcing `E[b_top]=p`. If both strict inequalities hold, the total mass is zero. Values outside the whole numeric interval are excluded by the unlocalized equation and bit bounds.

Two-bit cylinder positivity makes every pair moment containing a zero-mass bit vanish, and makes the pair moment with a mass-`p` bit equal the other bit's first moment. Thus a forced bit can be removed from **every** displayed equation, subtracting its fixed weight from `c` if necessary. The next step uses the same degree-two moments. No longer conditioning prefix is introduced. Induction proves the claim, including the fractional gap between consecutive integers. Finally `E[K-M]=(K-c)p` handles a narrower magnitude bound.

For a signed magnitude `k=(1-2s)M` constrained by `r-Qk=0`, with fixed scalar `r`, branch on the one quotient sign bit. The unsigned targets are `r/Q` and `-r/Q`. The preceding argument needs that sign event times at most two digit literals, and row localizers containing that sign event and at most one digit. The original row is quadratic, so degree four suffices. If `r/Q` is outside the permitted integral quotient interval, both sign-event masses are zero. This conclusion is independent of the number of magnitude digits. A zero quotient bound means the coordinate is identically zero and needs no digits.

## Energy forces sparse magnitude support

Let `P` denote all physical magnitude bits. Boolean reduction gives nonnegative coefficients in both `E` and `E-sum_{b in P} b`: every digit has weight at least one. For a set `S` of `B+1` distinct physical magnitude bits, write `P_S=product_{b in S} b`. Positivity and the energy-cap localizer give

    (B+1) E[P_S] <= E[P_S E] <= B E[P_S].

Hence `E[P_S]=0`. This uses degree at most `B+3`. A zero-mass positive monomial has zero expectation after any additional literal localization within the available degree: partition it over the added bits, obtaining a sum of nonnegative cylinder masses.

Descend through support sizes `s=B,B-1,...,1`, starting at the number of physical magnitude bits if smaller. Assume all positive magnitude monomials on `s+1` bits have expectation zero. Fix a size-`s` support `S` and assign the signs of the physical coordinates represented in `S`. At most `s` physical sign bits are needed, giving a cylinder `C_S` of degree at most `2s`.

Every unselected physical magnitude bit has zero mass jointly with `C_S`, including under further localizations within the degree budget. Thus every localized physical linear expression and the energy behave as if the unselected digits were zero. Let `v` be the resulting completely specified, nonzero physical integer vector. In particular,

    E[C_S E] = ||v||² E[C_S].

If `||v||²>B`, the energy cap kills the event. Otherwise `v` cannot be a graph word, by emptiness of the threshold. Some row has `r_i(v)/Q_i` outside its permitted integral quotient values. A divisible quotient of a physical vector within the energy cap automatically satisfies the original quotient bound, so no true graph word is excluded here.

Localize that row by `C_S` and apply the signed positional-integrality lemma. The total degree is at most `2s+4`. All unwanted physical terms still vanish: each contains a positive magnitude monomial on `s+1` bits, even when multiplied by an unselected physical sign, a quotient sign, and a quotient digit. Thus `E[C_S]=0`. Partitioning `P_S` over its relevant physical signs gives `E[P_S]=0`, completing the descent step.

At its end every physical magnitude bit has zero first moment. Pair-cylinder positivity then kills every term of the energy, giving `E[E]=0`, contrary to `E>=1`. Every localization used has degree at most `2B+4`.

## Consequences and limits

The theorem covers arbitrary rectangular homogeneous integer graphs and arbitrary written height. With `M` Boolean variables, generic exact LP proof search has size `M^{O(B)}` and rational coefficients of polynomial written length. In particular, `B=polylog(L)` gives quasipolynomial proof search in written input length `L`. The proof is symbolic and requires no new numerical replay. Its complexity scale is consistent with sparse-ball enumeration; it does not establish a faster general SVP algorithm.

Compiler outputs and height-compressed inputs can have `B` exponentially large in their written bit length. Neither height compression nor covariance relaxation makes numerical energy polylogarithmic. Rescaling the metric would destroy the unit cost charged to every active integer digit. Therefore this theorem does **not** establish the original unrestricted quasipolynomial goal, and does not exclude a better SA bound.

The [Hermitian covariance gap](../dyadic-single-row/HERMITIAN_COVARIANCE_GAP.md) supplies factors at every prime but no positive, compatible real digit marginals for this SA system. No SA lower bound follows from those factors alone. Conversely, the numerical-energy theorem supplies no polylogarithmic refutation for that family at large energy. A uniform bound in written size, or an exact growing Boolean pseudomoment construction, remains open.

The positional-integrality argument and support-erasure accounting were independently checked by the root and proof-audit agents. The conservative degree `2B+4` avoids unnecessary optimization of formal degree after Boolean reduction.

The root's [explicit scalar constructor](binary-scalar-sa/README.md) supplies
flat rational degree-two/four artifacts for the positional lemma, without an
LP call. All 98 fixed controls passed; a separate checker verified the 40
stored artifacts and their degree and sign conditions. This is evidence for
the constructive scalar step, not a numerical test of the general theorem.
