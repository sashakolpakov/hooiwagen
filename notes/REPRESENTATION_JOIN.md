# A native four-list search for one split-prime ideal

Let n be dyadic, 2^(n/4) ≤ p < 2^(n/4+1) prime, and let ω∈Fp have order 2n. Put

    I = {x ∈ Z^n : σ(x) = Σ_(j<n) ω^j x_j = 0 mod p},
    μ = min_(0≠x∈I) ||x||².

A classical randomized algorithm returns an actual shortest vector with probability at least 1−2^(−λ), using

    2^((0.1814+o(1))n) poly(S,λ)

bit work and memory. Every output is integral, with its congruence and energy checked. The error concerns missing the first feasible energy. This is an exponential bounded-error theorem, not a zero-error or quasipolynomial theorem. All lists and memory accesses are charged. There is no QRAM or random-residue hypothesis.

## A computable cap

Choose the least k with 2^k binom(n,k) ≥ (n+1)p. The signed vectors with exactly k nonzero coefficients have this cardinality and norm squared k. A residue bucket contains ℓ ≥ n+1 of them. For its distinct vectors v_i,

    Σ_(i≠j) ||v_i−v_j||²
      = 2ℓ Σ_i ||v_i||² − 2||Σ_i v_i||² ≤ 2ℓ²k.

Their differences belong to I. Hence μ ≤ 2kℓ/(ℓ−1) ≤ 2k+2 =: U. Integer binomial arithmetic computes this cap; finding the bucket is unnecessary. Small finite dimensions may use direct enumeration.

Put a=1717/50000=.03434. Since H₂(a)+a>1/4,

    U ≤ b₀n+o(n),  b₀=1717/25000=.06868.

The strict entropy inequality is certified by the exact integer inequality

    50000^200000 > 2^43132 · 1717^6868 · 48283^193132.

## Representations of one minimum

Analyze B=μ and fix a minimum f. Let o be the number of its odd coefficients. Split every even coefficient equally; at odd positions independently put

    g_j=(f_j+ε_j)/2,  h_j=(f_j−ε_j)/2,  ε_j∈{−1,1}.

Then f=g+h and

    q(g),q(h) = (B+o)/4 ± (1/2) Σ_(f_j odd) f_j ε_j.

The sum has variance at most B. At least half the 2^o choices satisfy

    q(g),q(h) ≤ Q := (B+o)/4 + ceil(√B) ≤ B/2+√B+1.       (1)

Their g-syndromes have multiplicity at most two. A difference of two distinct choices has squared norm at most o≤B. Equal syndromes force norm exactly B, so o=B and every odd-position choice is opposite. Such collisions only form complementary pairs. The algorithm tries every integer 0≤o≤B.

## Explicit half-list patterns

Take τ=ceil(√(n ceil(log₂(2n)))). For a vector of squared norm at most Q, guess positions and values of coefficients whose squares exceed τ. There are at most H=ceil(Q/τ) positions, with values bounded by V=floor(√Q). Remove this heavy vector v. Some cyclic half-window and its complement both have energy at most (Q−q(v))/2+τ: successive window energies differ by at most τ, and opposite windows have complementary energies. Try all n cuts. The lattice is unchanged; these are coordinate partitions.

For each heavy guess and cut enumerate the two integer half-balls of squared radius (Q−q(v))/2+τ, forcing residual coefficients to zero at guessed heavy positions. Their sum with v is the proposed g. Repeat independently for h. A computable upper bound on the combined pattern count is

    K = [n(H+1)(1+2nV)^H]² = 2^O(√(n log n)).              (2)

Assign every balanced representation in (1) a canonical admissible pattern. One enumerated pattern has at least 2^(o−1)/K representations and 2^(o−2)/K distinct g-syndromes. No good-pattern sampling is assumed.

Write Θ(t)=Σ_(z∈Z) t^(z²). For fixed 0<t<1 each of the four input lists has size at most

    L ≤ Θ(t)^(n/2) t^(−(B+o)/8−o(n)).                    (3)

The extra exponent is O(τ+√n). Prefix enumeration has polynomial work per emitted vector: each admissible prefix has a zero extension. All half-list vectors are explicitly stored.

## A shared affine filter

Set M=max(1,floor(2^o/(64K))). For M=1 omit the filter. Otherwise choose independent uniform A∈Fp*, b∈Fp, and an interval J of size floor(p/M). Retain intermediate pairs forming g and h when

    Aσ(g)+b ∈ J,       −Aσ(h)+b ∈ J.                     (4)

For g+h=f∈I, the two tests give the same result. The cap U and the prime interval give p≥2M for all sufficiently large n. For a good pattern there are at least 16M distinct target labels. An affine permutation sends two distinct labels to a uniform ordered pair of distinct field elements. The number passing has mean at least eight and variance at most its mean. Its probability of being nonzero is at least 8/9.

Construct each pair list by sorting its half-lists by affine residue and enumerating pairs whose sum lies in the modular interval. Each individual pair passes with probability at most 1/M, regardless of the residue distribution. The expected raw pair-list size is at most L₁L₂/M≤L²/M. Cap raw enumeration at 64 ceil(max(1,L₁L₂/M)), using actual input sizes, and abort the trial on overflow. Markov costs at most 1/64 probability per list.

After each intermediate join enforce the ACTUAL energy q(g),q(h)≤Q. The half-list slack is not passed to the root. A good-pattern trial still succeeds with constant probability. Independent repetitions amplify it.

## Checking all root collisions

Sort the filtered lists by full syndrome and inspect every opposite-syndrome pair. Compute q(g+h) itself. Retaining only a minimum-energy vector per label would be incorrect because of cross terms.

For B≤μ, every syndrome fiber among vectors satisfying (1) has at most

    F_B = 100U exp(100(n+1)/√B)                            (5)

points, for sufficiently large B. Distinct fiber points have squared distance at least B. If Q<B/2−1, pairwise-distance averaging already gives O(B) points. Otherwise lift the points to the sphere of radius √Q in R^(n+1); distances cannot decrease. A cap centered at a u, where a²=Q−B/2+1, lies in a ball of squared radius B/2−1. Its population is at most B/2 by the same pairwise-distance identity. For large B its cosine squared is at most 5/√B, and its measure is at least .01 exp(−20(n+1)/√B). Averaging cap populations proves (5), with slack.

The cap estimate requires no constructive packing. For dimension D, write a uniform direction as Z/||Z|| with Z standard Gaussian. If cap cosine s≤1/2, the independent events Z₁∈[2s√D,2s√D+1] and Σ_(i>1) Z_i²≤2D imply membership for sufficiently large D. Their joint probability is at least .01 exp(−3s²D).

First exhaust the full integer ball up to n^(2/3), costing 2^O(n^(2/3)log n), and return its minimum if one exists. Thereafter (5) is 2^o(n). For an integer cap use F̂_B=100U·2^ceil(200(n+1)/floor(√B)), which exceeds F_B. Cap root inspection at (|G|+|H|)F̂_B; for B≤μ it never discards a trial. In a fixed pattern the heavy vector and disjoint halves determine each intermediate vector uniquely, so duplicate records do not inflate this bound.

## Total bit work and correctness

Try integer B upward to U, all o≤B, and all patterns. For each pattern run O(λ+1) independent capped trials. Return upon finding a checked nonzero vector of energy at most B. A false YES at B<μ is impossible. At B=μ one good pattern succeeds with constant probability per trial, so this threshold is missed with probability at most 2^(−λ), after fixing the repetition constant. For B>μ the geometric guarantee may fail, but both raw-output caps and the root-inspection cap remain enforced. A wrong minimum or final failure requires missing B=μ.

Records have polynomial bit size: coefficients O(√n), energies O(n), log p=O(n). Classical mergesort and batch interval joins suffice. A modular interval splits into at most two ordinary intervals. Sorted sweeps enumerate pairs with work proportional to inputs and emitted records; sequential rewinds are charged to the records just emitted. Root groups use sequential nested scans charged to candidate pairs. Thus explicit sequential lists and ordinary bit arithmetic suffice; there is no unit-cost coherent memory lookup. Boolean-circuit simulation adds polynomial overhead per record.

Every pattern, emitted pair and root check is charged in

    max(L,L²/M) · 2^o(n) poly(S,λ).

For t=1/56, the pair-list exponent is increasing in o≤B; its maximum is at o=B≤b₀n+o(n). It dominates the input-list exponent. The resulting rate is

    c = log₂Θ(1/56) + (b₀/2)log₂56 − b₀ < .1814.          (6)

Indeed Θ(1/56)≤1+2/56+(2/56⁴)/(1−1/56⁵)=15971224611/15420489700=:A/D. The strict bound in (6) follows from the exact integer inequality

    A^50000 · 56^1717 < 2^12504 · D^50000.

The pattern count, threshold scan, repetitions, small-energy stage and (5) contribute only 2^o(n) poly(S,λ). Memory is bounded by the explicit input and capped pair lists, hence by the same bound as time.

## Recursive scope

The shared root filter uses the known equality σ(g)+σ(h)=0. An internal target is variable. Independent new filters need not share this complementary-survival property; nested intervals using the same affine map introduce correlations not controlled by the two-point calculation. A recursion returning the same filtered root lists must also pay for their output size. No recursive o(n)-exponent or quasipolynomial bound is asserted.
