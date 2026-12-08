# Audit of relative denominator descent, its computation, and coverage

The relative-denominator theorem is a valid sufficient descent test. Its specified arithmetic computations are available in deterministic polynomial time in the dyadic presentation. What is missing is coverage: the theorem does not ensure that arbitrary inputs admit a passing descent, even after allowing scalar changes of chart. The shortest-profile allocation result supplies a separate obstruction to independent local sampling, not a replacement quantum optimizer.

## Computing the module-generator parameter

The cited Biasse–Fieker–Hofmann paper supports the claim: Theorem 34 gives deterministic pseudo-HNF, while Algorithm 6 and Proposition 43 give pseudo-SNF with explicit polynomial dependence on field degree, discriminant bit length, and basis constants. Section 5 uses small auxiliary primes to keep deterministic finite-field factorization within polynomial cost; it does not require factoring the input ideal or computing its class. The general-field preprocessing assumptions include a supplied maximal order and primitive element; Section 3 warns that its general primitive-element search can be exponential. Those assumptions must be discharged when applying the theorem in variable degree. [Paper, Sections 3, 5, and 7](https://arxiv.org/html/1612.09428).

They are discharged explicitly here. In R_m=Z[X]/(X^m+1), the power basis is integral and its multiplication constants are zero or ±1. The primitive element X and polynomial X^m+1 are already given. The trace matrix is m times a signed permutation matrix. Therefore its inverse denominator is m, and the rows of mT^{-1} generate R_m itself; the auxiliary ideal representation needed by the normal-form algorithm can be supplied trivially. The discriminant has logarithm m log m. These data have polynomial size and need no class oracle. The case m=1 is ordinary integer normal form.

Given an ordinary integer basis of A⊂R_n, group its coordinates in the relative basis of R_n over R_m. The resulting n vectors are an R_m-generating system for A: their R_m-span is contained in A because A is an ideal, and contains their original integer span A. This supplies the full-rank pseudo-HNF input. Compare its output with the free relative basis of R_n using pseudo-SNF. Unit-ideal tests on the resulting nested invariant ideals determine c without prime factorization.

Why does counting nonunit invariant ideals give the minimum generator number? Each torsion summand b_i/(d_i b_i), with b_i invertible, is cyclic: an invertible module over the finite ring R_m/d_i is free of rank one. Thus the number of nonunit d_i is an upper bound. Because the nonunit d_i form a nested list, one maximal ideal containing the largest nonunit factor contains all of them. Reduction modulo that maximal ideal requires exactly that many generators, proving equality. A bare integer Smith form would not by itself retain this R_m-module information, but no such shortcut is needed.

## The sufficient geometric argument

I checked the delicate steps in [RELATIVE_DENOMINATOR_DESCENT](../dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md). The first minimum-density filtration space is scalar-stable by uniqueness. Twisting by an invertible ideal multiplies every saturated field-subspace covolume by the corresponding ideal norm power, so the least normalized determinant scales uniformly. The support inequality uses supermodularity of the logarithm of the supported subgroup order; rotating the block support counts every position equally. The dyadic tower crossing then gives the stated lower bound outside U_n. Inside U_n, the metric sandwich handles at least two blocks and the relative trace handles a single block. The proof does not require computing the minimum-density quantity g.

A nontrivial annihilator necessarily has W≥1 and c≥1. Consequently a passing nontrivial step requires m²≤δn/(2r). A routine degree-halving step cannot pass with nontrivial annihilator under these thresholds. When the annihilator is trivial, the input module is already the extension of the acquired child. Neither case supplies a theorem that all inputs descend.

Even trivial annihilator does not make the metric test automatic in a fixed chart. For n≥4, take L=R_n, the unit w=1+X+X², and metric

    q(x)=||x/w||_coefficient².

The element w is a unit because it is (1−X³)/(1−X), and the automorphism X↦X³ preserves the norm of 1−X. This is an integral positive invariant Gram. Its complete shortest shell is w times the signed root monomials, with minimum one. Every such vector has both even- and odd-indexed nonzero coefficients, so none lies in any proper standard dyadic subfield. Yet L∩K_m=R_m and A=R_n for every proper m. The metric test must therefore fail. A scalar rechart by 1/w makes this example easy, so this is solely an illustration of chart dependence, not a hardness example.

## Checking the all-chart chain obstruction

The independent class-count argument developed with the other agents survives scalar recharting. At a rank-one step I→U over degrees d→m, put J=UR_d⊂I. Invertibility gives

    Ann(I/J)=J I^{-1},   hence [I]=[UR_d][A]^{-1}.

Changing charts only introduces principal factors. For a complete chain ending in degree m, extend all correction ideals to the initial K_n and multiply them. The norm condition at each step gives

    log_2 N(product extended A_i)
       ≤ (n/4) sum_i 1/d_{i+1} ≤ n/(2m).

For X=2^{n/(2m)}, the number of integral K_n ideals of norm at most X is at most X² zeta_K(2)≤2^{n/m} zeta(2)^n. The terminal field contributes at most h_m ideal classes, with h_m≤exp(O(m log m)) from the usual ideal representative bound and the same counting estimate. Thus all such chains, across all scalar charts, cover at most exp(O(n)+O(m log m)) input classes. For polylogarithmic terminal degree this is negligible relative to the n^{n/4}exp(−O(n)) unitary classes in [IDEAL_CLASS_MINIMUM](../../IDEAL_CLASS_MINIMUM.md). This rules out universal coverage by these certified descent chains; it does not rule out other reductions or global algorithms.

## Allocation density and the quantum question

[SHORTEST_PROFILE_ALLOCATION_DENSITY](../dyadic-single-row/SHORTEST_PROFILE_ALLOCATION_DENSITY.md) retains an arbitrary base shell and bounds the successful fraction under independent uniform fine-site choices by 2^{-t}. Its guard and orthogonal decomposition genuinely give an algorithm after acquiring the supplied lower-field chart: solve the base lattice and lift. Generic cost 2^{O(m)} is quasipolynomial when m is polylogarithmic in n, but remains superquasipolynomial for n=m^4. Calling the base solve, correlated allocation selection, or a global polarized-class optimizer a quantum primitive does not price it.

Amplitude amplification of the stated independent sampler would still have exponential dependence on t if that sampler were the only access model. The theorem is not a black-box lower bound: the actual input can reveal useful correlations or the denominator mask, and the displayed family explicitly allows such recovery. Likewise, exponentially many distinct class states do not imply large Boolean SA degree. A low-degree proof can use arithmetic relations without enumerating every state. Establishing a degree lower bound would require actual pseudomoments or a proof-system reduction; establishing a better upper bound requires a uniform certificate construction beyond the numerical-energy support descent already proved.

## Closed form in the natural scalar-graph chart

There is a stronger limitation in the unaltered physical graph chart. Write Q=2^k, e=n/m and

    H=Σ_{j=0}^{e−1} X^j H_j(X^e),
    t=min(mk, min_{j>0} v_{pi_m}(H_j)),
    I=pi_m^(mk−t) R_m.

For x,y in the base field, y=Hx mod QR_n requires H_j x∈QR_m for every j>0. Therefore the acquired child consists exactly of x∈I and y=H_0x+Qz with z∈R_m. After extension, it is the kernel of the surjective first-coordinate map Γ→R_n/IR_n: on x∈IR_n, the foreign part of Hx already vanishes modulo Q. Consequently

    Γ/U_n ≅ R_n/IR_n,
    A=IR_n=pi_n^a R_n,   a=e(mk−t),
    W=a,   c=min(e,a).

If A is nontrivial, a is a positive multiple of e, so c=e=n/m. The rank-two descent condition c≤δn/(4m²) would imply 1≤δ/(4m), which is impossible. Thus this test in the natural physical chart can pass only when every foreign block H_j vanishes modulo Q, so the graph is already an exact extension of its lower-field graph. This is a limitation of this chart and criterion; it does not exclude a successful different chart or a different descent theorem.

## Exact profile support is also not uniformly small

A direct corollary of the existing ideal-class count concerns exact sparse profiles. Write a positive integral Hermitian value as

    σ=a_0+Σ_{j=1}^{n/2−1} a_j(ζ^j+ζ^{−j}),   av(σ)≤n.

Fourier coefficient extraction and positivity give |a_j|≤av(σ)≤n. The number with at most k nonconstant nonzero coefficients is consequently at most

    n Σ_{j≤k} binom(n/2−1,j)(2n+1)^j.

Each such value covers at most exp(O(n)) ideal classes by the divisor argument in IDEAL_CLASS_MINIMUM. For any fixed ε>0, taking k≤(1/4−ε)n covers only an exp(−Ω(n log n)) fraction of its unitary classes. Their canonical minima have energy at most n, so almost every such class requires linear exact profile support. This is a corollary about the fixed real power basis, not a new lower bound for Boolean proof degree. Galois automorphisms merely permute the paired lags; arbitrary changes of profile basis and approximate tails need their own analysis.
