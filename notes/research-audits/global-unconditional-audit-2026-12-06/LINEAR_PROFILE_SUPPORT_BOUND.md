# Most canonical unitary classes require linear exact profile support

This is a direct corollary of the class and divisor counts already proved in [IDEAL_CLASS_MINIMUM](../../IDEAL_CLASS_MINIMUM.md). It obstructs exact sparse-profile acquisition in the standard real power basis. It does not establish a Sherali–Adams degree lower bound.

Let n be a sufficiently large dyadic degree and let H_n denote the subgroup of ideal classes represented by J/Jbar. Fix 0<ε<1/4. Except for a fraction

    exp(−ε n log n + O(n)),

no class in H_n admits any representative, positive integral invariant metric, and nonzero vector of squared energy at most n whose Hermitian value has at most (1/4−ε)n nonconstant active real power-basis coefficients. In particular, the canonical integral unimodular representatives supplied by the existing theorem have shortest energy at most n, and almost all of their shortest profiles require linear support.

Write the Hermitian value as

    σ=a_0+Σ_{j=1}^{n/2−1} a_j(ζ^j+ζ^{−j}).

It is a totally positive algebraic integer. Its mean is a_0, the vector's squared energy. Fourier extraction gives

    |a_j| = |av(σ ζ^{−j})| ≤ av(σ) ≤ n.

Thus a_0 has at most n possibilities and each remaining coefficient has at most 2n+1 possibilities. Profiles with at most k active nonconstant coefficients number at most

    n Σ_{j≤k} binom(n/2−1,j)(2n+1)^j
       ≤ n 2^{n/2}(2n+1)^k.

For a vector x in an ideal I with integral metric q_α, put B=(x)I^{-1}. It is integral, represents [I]^{-1}, and satisfies (σ)=P B Bbar with P=αI Ibar integral. Therefore B divides (σ). The existing divisor estimate bounds the number of such B, and hence the classes represented by one σ, by exp(O(n)) when av(σ)≤n. Combining this with |H_n|≥n^{n/4}exp(−O(n)) gives a covered fraction at most

    exp((k−n/4)log n+O(n)).

Taking k≤(1/4−ε)n proves the claim. All metric and vector choices are charged by the same finite collection of integral σ; no prior bound on their coefficient presentations is assumed.

The profile αx xbar is unchanged by an isometric scalar rechart: replacing I by zI changes α to α/(z zbar) and x to zx. Galois automorphisms permute the paired power-basis lags up to sign. The stated exact support bound therefore survives these changes. It does not cover an arbitrary profile-dependent change of basis or approximate sparse tails.

A dense profile may still have a short arithmetic circuit or a low-degree proof. Counting dense coefficients, ideal classes, or allocation states does not construct feasible low-degree pseudomoments. Consequently this corollary supplies no proof-complexity or general exact-SVP lower bound.
