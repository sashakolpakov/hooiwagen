# Exact shell checks and the cost of recovering a hidden filter chart

The 192-case replay certifies all 77 positive decisions of the axis test. It rejects 40 inputs whose entire shortest shell still consists of the axes. The variable-weight and spiked-filter theorems use complete enumeration after chart recovery and can also return nonaxis minima. This replay exercises the native-chart terminal predicate only. [Two-filter replay](../../../../code/experiments/integral_filter_certificate.gp) · [Variable-weight theorem](../../../VANISHING_FILTER_WEIGHT_SVP.md) · [Spiked-filter theorem](../../../SINGLE_SPIKE_FILTER_ENERGY.md)

## What was tested

For each degree the script uses 32 PARI seeds `2026120600 + 100*n + sample`, where `sample=1,...,32`. Each seed draws two independent sign filters and reuses their pair at both weights. The positive integral Gram is denom·FᵀF + GᵀG, where denom is 1 or 1000 and F,G are negacyclic convolution matrices. Thus 192 tests use 96 sampled pairs. There are only 123 distinct written Grams, before identifying proportional or isometric metrics.

| Degree | Weight | Accepted, axes only | Rejected, axes only | Rejected, axes and ties | Rejected, shorter word | Distinct Grams |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 15 | 0 | 17 | 0 | 3 |
| 4 | 1/1000 | 0 | 15 | 17 | 0 | 4 |
| 8 | 1 | 18 | 2 | 10 | 2 | 23 |
| 8 | 1/1000 | 20 | 0 | 0 | 12 | 29 |
| 16 | 1 | 17 | 12 | 3 | 0 | 32 |
| 16 | 1/1000 | 7 | 11 | 0 | 14 | 32 |
| **Total** | | **77** | **40** | **47** | **28** | **123** |

The predicate computes the exact rational inverse. With primal diagonal and maximum off-diagonal magnitude T,a, and dual counterparts D,c, it requires Tc<1 and a·floor(T(D−c)/(1−Tc))<T. Of 115 rejections, 84 failed the first check and 31 failed the second. All 192 then ran PARI qfminim and a separate integer traversal through the axis grade. The latter checks unimodularity of Gram-LLL reduction, uses rational LDL with integer square-root endpoints, includes both signs in the original coordinates, and compares the full signed minimum shell. Both routes use PARI arithmetic. Their shells agreed in every case. [Predicate proof](../../../UNEQUAL_FILTER_HIDDEN_SVP.md) · [Integer traversal](../../../../code/experiments/exact_gram_ball.gp)

On an Apple-arm64 host with GP/PARI 2.17.4, `gp -q experiments/integral_filter_certificate.gp` exited 0 in 1.49 seconds. I separately instrumented temporary copies to increment a counter at entry to visit, record the length of each axis-grade ball, and count distinct Str(gram) within each row. This counted 190,346 visited prefixes including roots and leaves, and 12,016 leaves including one zero per input. The degree-16, weight-1/1000 row accounts for 163,744 prefixes and 6,720 leaves. PARI's internal nodes were unavailable. The diagnostic kept every shell assertion and exited 0. Neither run called a quantum routine or tested a spike or an unknown basis.

The script fixes seeds and corpus. I found no separate pre-outcome manifest or preregistration for it. It was untracked in the available publication checkout at commit 3c7f7f4. The earlier fixed-weight audit manifest expressly excludes the new regimes and does not list this script. This is a reproducible finite regression check. The SHA-256 hashes recorded at this audit are `bb8d074bb26d5945aa38ee97683ef8c2930fdd84a10d599ba287e89d6a0ce74e` for the driver and `57cd8c0eb22b8aa27d2d61faef7c77e505fda2c93a9a7ee69da61d50e43dedc3` for the traversal. [Earlier manifest](../../../../code/research-audits/original-target-2026-12-05/continuation/unequal-filter-fixed-audit/manifest.json)

## End-to-end cost of the written grid algorithm

Let L=log(2n), l=log(2+L), d be the largest nodal ring rank, and β the input bit length. The quantile proof gives d=O(1+ε⁻¹log(2+1/ε)), where ε is minus the normalized logarithmic energy. The grid of spacing c·d⁻⁴ on [0,C log(2d)] has O(d⁴log(2d)) points. There are at most binomial(O(d⁴log(2d)),d)=exp(O(d log(2d))) increasing tuples. Summing over dyadic ranks up to d preserves this bound. The uniform alternative of spacing d⁻⁵ on [0,d] has d⁶+1 points and satisfies the same asymptotic bound. This prices the written deterministic search independently of the hidden coordinates. When the two-filter weight is known, bisection of its CDF also supplies a single rounded tuple. [Quadrature, separation and rational node generation](../../../QUANTILE_STENCIL_FILTER_ENERGY.md)

Each tuple produces an ordinary nd-dimensional rational Gram. The nodes use O(log(2d)) bits each. Coefficient products have polynomial bit size, and determinant bounds give polynomial bit size for the inverse metric. Compute fractional ideal powers in HNF after clearing a denominator. The logarithms of the denominator and ideal index grow at most linearly in the power times their written bounds. The resulting auxiliary input is polynomial in n,d,β with fixed exponent. Corollary 9.9 prices one rank-d call by poly(β,n,d) exp(O((d²L+d⁴)²)). At most d−1 root candidates are tested per returned polynomial. Factorization, prescribed-generator checks and product gates have polynomial overhead. For a verified chart the sharper TD≤3 ceil(log₂(2n)) gate bounds complete enumeration by exp(O(L²)) poly(β). Charging all tuples, candidates and constant expected repetitions gives

    poly(β,n,d) exp(O(d log(2d) + (d²L+d⁴)² + L²)).

The broader proof with a TD≤O(L³) gate gives L⁴ in the last summand. The sharper terminal bound additionally uses the reciprocal-heat concentration argument in the spiked-filter note. For two filters the first-filter reciprocal bound and a forward mean at most 2+oₚ(1) suffice. The expected time is over internal randomness on each good input, whose probability tends to one. No bound on the expectation over exceptional random inputs is established. [Filtration cost and certificate](BINARY_METRIC_RANK_COMPLEXITY.md#filtration) · [Sharp terminal gate](../../../SINGLE_SPIKE_FILTER_ENERGY.md#exact-recovery-and-cost-on-the-marked-input)

| Distribution and parameter range | Sufficient rank | Log grid count | Log time, excluding fixed polynomial bit factors, with sharp gate |
|---|---|---|---|
| Two filters, L⁻ᴬ ≤ t ≤ 1 | O(L^A) | O(L^A l) | O(L^(4A+2) + L^(8A)) |
| One spike, L⁻ᴬ ≤ λ ≤ Λ | O(L^(2A) l) | O(L^(2A) l²) | O(L^(8A+2) l⁴ + L^(16A) l⁸) |
| Either, parameter bounded below by a fixed positive constant | O(1) | O(1) | O(L²) |

Constants can depend on A and on the fixed upper bound Λ for the spike. For two filters ε=t log(1/t)/(1−t²), including the continuous value 1/2 at t=1. The logarithms cancel in ε⁻¹log(2+1/ε)=O(1/t). For the spike ε is half the integral of (1−exp(−s))²/s from zero to λ, giving ε=λ²/4+O(λ³). The empirical comparison costs O(d² W₁). The proved inverse-power bounds on W₁ dominate every displayed polylogarithmic rank as n tends to infinity. No practical threshold degree follows. A fixed physical spike bₙ=1 gives λ=1/(nσ²), outside the guarantee.

For example, the explicit sufficient dyadic rule dε≥40 log(2d)+4 first passes at d=1,024 for t=1 and at d=131,072 for t=1/1000. At the latter rank the literal d⁻⁵ grid has at least d^(5d)>10^3,353,811 tuples by binomial(M,d)≥(M/d)^d. These are the sizes of specified sufficient constructions. Smaller stencils or search menus may suffice. In particular a mesh on the one-dimensional underlying parameter can replace the full tuple search; the rank-dependent filtration cost remains.

## Independent Bernoulli congruence check

I froze a separate finite algebra test before running it. At each degree n=4,8, it exhausts every binary vector B for biases 1/4, 3/4 and 1/2, giving 816 cases with no statistical sampling. The supplied coordinates are in R=ℤ[X]/(Xⁿ+1); the real subring has basis the first d=n/2 powers of X+X⁻¹. Put S=∑Xʲ, π=1−X and δ=ππ̄. For q=4, a=1 or 3, set f=4B−aS, z=πf/2, and h=f f̄. The script checks z=−a+2πB≡1 modulo 2R, and δh=4zz̄ exactly. The ordinary coefficient content c of zz̄ is odd, so g=zz̄/c also equals 1 modulo 2 in the real order. [Frozen protocol](../../../../code/research-audits/original-target-2026-12-05/continuation/bernoulli-twist-congruence/protocol.json) · [Source](../../../../code/research-audits/original-target-2026-12-05/continuation/bernoulli-twist-congruence/replay.py)

All 544 q=4 cases passed. For each, the HNF of V=g O_F has odd determinant, so V∩2O_F=2V. Solving Hx≡e₁ modulo 2 from this basis yields r∈V matching the primitive residue. The script explicitly verifies h/c∈(4/δ)r+2V₀, with V₀=(4/δ)V. The chosen representative differs from g in 528 cases. The determinant ratio of 2V₀ to V₀ is 2ᵈ, exactly a factor 2 in geometric-mean lattice length. This factor concerns the affine kernel. A factor-2 improvement in the physical minimum does not follow. At q=2 the additional check enumerated the fair-coordinate residual support of the primitive norm modulo 2. It found one residue of multiplicity 16 at n=4, and four residues of multiplicity 64 each at n=8, equal to 1+Y²·O_F/(2) with Y=X+X⁻¹. The 816 cases completed in 5.53 seconds, exit 0, with no assertion failures. No filtration or hidden chart recovery was used. [Full result](../../../../code/research-audits/original-target-2026-12-05/continuation/bernoulli-twist-congruence/result.json)
