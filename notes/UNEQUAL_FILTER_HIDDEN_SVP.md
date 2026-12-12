# Hidden convolution lattices with unequal filter weights

Let R = Z[X]/(Xⁿ+1), with n a power of two. Choose independent polynomials f and g with independent uniform sign coefficients. Fix a rational 0 < t ≤ 1, independently of n. Give R the squared length q(x)=||fx||²+t||gx||² in the coefficient norm. The algorithm receives the Gram matrix and multiplication by X in an arbitrary integral basis. A common positive rational scale is allowed. The coefficient basis and both filters are unknown.

**Theorem.** On a fraction tending to one of these inputs, a zero-output-error quantum algorithm finds the entire shortest shell in expected time exp(O_t(log²(2n))) poly(β), where β is the written input length. On this fraction the shell consists of the 2n signed rotations of the hidden generator. Both assertions hold for any fixed symmetric bounded integer coefficient distribution of positive variance, using the same law for both filters. This is a running-time guarantee per good input. An ensemble-wide expectation over exceptional inputs is a different question.

The new step selects a polynomial metric for the repository's canonical filtration. The filtration and the final prescribed-generator algorithm are existing tools. At t=1 the earlier trace criterion already applies. A weak second filter is where the energy test improves the trace range.

## An evaluation test using logarithmic energy

Put K=Q(ζ₂ₙ), F=K⁺. Let V=h O_F be given as a fractional ideal with an unknown totally positive generator h. Write b=N(V)^(1/[F:Q])=GM(h). Suppose the empirical law of h_σ/b converges in probability to a specified probability measure μ on the positive half-line, with uniformly negligible positive logarithmic tails in probability. Assume μ has bounded density, finite mean, integral of log x equal to zero, and

    I = ∫∫ log|x−y| dμ(x)dμ(y) < 0.

For d≥2 take distinct positive nodes a_i and let P_i(z)=∏_{j≠i}(z−a_j). Give M=⊕_{j=0}^{d−1}(VO_K)^(−j)T^j the metric making P_i(T/s) orthonormal at every embedding. Use positive rational s with s/b tending to one by exact root approximation of the ideal norm. Rational nodes give a rational Gram. For Δ=∏_{i<j}|a_i−a_j|, the absolute coefficient determinant of the unscaled basis is Δ: evaluate at the nodes and divide the diagonal determinant by the monomial Vandermonde determinant. Thus the logarithm of the normalized determinant in length units times the geometric mean of the local evaluation norms is

    (d−1)/2 log(s/b) − (log Δ)/d + av_σ log ||(P_i(h_σ/s))_i||₂.

Evaluation at h maps M into O_K. If the display is negative, every polynomial in the first nonzero canonical filtration term vanishes at h. Compute the term, choose a nonzero polynomial, factor over K, and test its linear roots for positivity, reality and equality of their principal ideals to V. The degree bounds the number of candidates. Fixed-module-rank quantum filtration, rational Gram construction, ideal arithmetic and factorization have the claimed degree and bit costs. [Evaluation lemma and filtration source](TRACE_BOUND_EXACT_SVP.md)

Draw d independent nodes from μ, and independently Y from μ. Almost surely the nodes are distinct. Away from the nodes,

    log ||P(Y)||₂ ≤ Σ_i log|Y−a_i| + (log d)/2 + log⁺(1/min_i|Y−a_i|).

If the density is at most C, the last term has expectation at most 1+log⁺(2Cd) by a union bound conditional on Y and integration of the tail. Also E log Δ/d=(d−1)I/2. Hence the expected limiting logarithm for the metric is at most

    (d+1)I/2 + (log d)/2 + 1 + log⁺(2Cd).

For sufficiently large fixed d this is negative. Fix a tuple with strict inequality and perturb it to distinct positive rational nodes. The function log ||P(x)||₂ is continuous and bounded below, since the polynomials have no common zero. Its positive part grows as O_d(1+log⁺ x). These bounds persist near a fixed distinct tuple. Thus the rational perturbation preserves strictness, and the empirical expression in the preceding section is strictly negative with probability tending to one. The algorithm uses the public ideal and a distribution-specific metric. It never needs the conjugates of the hidden generator to construct this metric.

For the explicit laws below this constant preprocessing is effective. Pick a degree by the bound, enumerate rational tuples, and dovetail precision when certifying their one-dimensional integrals by rational interval arithmetic. On compact intervals the sum of squares has a positive minimum. For each tuple an exponential tail bound times O_d(1+log⁺ x) controls the discarded integral. The density and its normalization are computable. The strict witness guarantees termination. This proves a complexity statement for fixed t. At t=1/1000 the expectation estimate already works at d=8192 using C≤1; the construction of a practical stencil in that degree is a separate problem.

## The law of two unequal filters

Scale h=f f̄+t g ḡ by n times the coefficient variance. At a complex embedding its limiting law is Y=A+tB for independent mean-one exponentials A,B. For 0<t<1 the densities of Y and |Y−Y′|, with Y′ an independent copy, are respectively

    (exp(−y)−exp(−y/t))/(1−t),    (exp(−y)−t exp(−y/t))/(1−t²),     y>0.

The second formula follows by convolving centered Laplace laws of scales 1 and t. Therefore

    E log Y = −γ − t log(t)/(1−t),
    E log|Y−Y′| = −γ − t² log(t)/(1−t²),
    I = E log|Y−Y′| − E log Y = t log(t)/(1−t²).

This is strictly negative at every fixed t>0, with limit −1/2 at t=1. The test uses the law of Y/exp(E log Y).

The Fourier samples for bounded integer coefficients are dependent. Normalized real and imaginary Fourier rows at distinct embeddings modulo conjugation are orthogonal and have entries O(n^(−1/2)). The triangular-array central limit theorem gives joint Gaussian limits uniformly along any sequence of nonconjugate pairs. The second moment method now gives convergence of the empirical averages of bounded continuous tests. The independent filters give a small-ball bound O_t(u²) for their combined normalized squared magnitude ≤u down to u=n^(−3/4). With probability tending to one no embedding falls below that cutoff. Integrating the bound above this cutoff controls the reciprocal and negative-log tails in probability. Bounded positive moments control the positive logarithm. This justifies the geometric-mean normalization. For uniform lag estimates use the smooth truncated reciprocal argument below with the second input z replaced by √t z. Its constants are finite at fixed t>0. [Fourier small balls and inverse-lag convergence](RANDOM_INTEGER_FILTER_SVP.md)

## Exact shell and verification

The marked input yields a fractional ideal J and a positive scalar α by rational linear algebra, with squared length av(α x x̄). In the hidden model J=vR and h=α v v̄, including any common scale. The Hermitian value ideal V in F is h O_F. For every retained root h′, run the invertible-lattice prescribed-generator algorithm with metric α/h′. Check that the resulting generator v′ spans J over R and has α v′v̄′=h′. Both checks are exact. Its signed scalar rotations now supply a candidate coefficient basis. [Rank-one value ideal and normalization](TRACE_BOUND_EXACT_SVP.md) · [Lenstra and Silverberg, Theorem 1.3](https://www.math.uci.edu/~asilverb/bibliography/CMorders.pdf#page=2)

Let T,D be the diagonal entries of H,H⁻¹ and a,c their maximum absolute off-diagonal entries in this basis. For x∈Zⁿ write m=||x||². For x≠0 with xᵀHx≤T, Cauchy–Schwarz and ||x||₁≤m give

    (1−Tc)m ≤ T(D−c),       xᵀHx ≥ Tm−a m(m−1).

If Tc<1, put M=floor(T(D−c)/(1−Tc)). If aM<T, every 2≤m≤M has cost greater than T. Thus the signed axes are the complete shortest shell. Any candidate that passes certifies the actual input.

In the true chart normalize H by the common scale, coefficient variance and n. Then T→1+t, D→−log(t)/(1−t), and a,c→0 in probability; at t=1 use D→1. Thus the certificate passes with probability tending to one. It passes for the dual upon switching H and H⁻¹. Repeating the quantum filtration whenever no candidate passes gives zero output error, with constant expected trials on the good inputs. A fixed number of trials gives the bounded-error version. Alternatively, in a verified chart with bounded TD, Fincke–Pohst enumeration using the dual coefficient axes has polynomial cost through T. [Dual-basis enumeration](https://doi.org/10.1090/S0025-5718-1985-0777278-8)

## Comparison and the one-filter endpoint

At t=1/1000 the limiting primal minimum divided by its determinant scale is 1.770568…, the dual minimum times that scale is 3.909245…, and their product is 6.921585…. These are actual minima ratios because both shells have just been identified. They exceed the earlier unshifted and rational-shifted trace cutoffs. The earlier common-scalar bounded-product guarantee also gives no conclusion at this product. The comparison is between sufficient conditions; it does not give a lower bound for alternative algorithms. [Earlier trace bound](TRACE_BOUND_EXACT_SVP.md) · [Rational-shifted bound](SHIFTED_TRACE_BOUND_EXACT_SVP.md) · [Common scalar recovery](research-audits/original-target-2026-12-05/continuation/BINARY_SCALAR_LAURENT_RECOVERY.md)

With a single filter W=e^γ A has E log W=E log|W−W′|=0. For any fixed positive definite metric common to all embeddings on d consecutive Laurent monomials, draw d independent samples W_i. Hadamard's inequality for their evaluation matrix in an orthonormal basis gives log(nd)+E log U≥(d−1)E log|W−W′|/2=0 in determinant-normalized coordinates. The Laurent shift contributes a multiple of E log W=0. Thus this fixed-metric marginal-law proof loses its strict inequality at zero secondary weight. Input-dependent arithmetic information and other algorithms are still available to investigate. The supplied-chart one-filter algorithm and the arbitrary marked rank-one problem have different inputs. [Further energy calculations](LAURENT_FILTER_LOG_ENERGY.md) · [Supplied-chart theorem](RANDOM_INTEGER_FILTER_SVP.md)

## A distributional criterion beyond the explicit integrals

Let X have bounded continuous density, finite mean and finite absolute log moment on the positive half-line, with survival function S. Suppose S(x+s)≤S(x)S(s) for x,s≥0, strictly on a set of positive measure for f(x)dx ds. For an independent copy X′,

    P(|X−X′|>s) = 2 E S(X+s) ≤ 2 S(s) E S(X) = S(s).

Integrating the strict survival deficit against ds/s gives E log|X−X′| < E log X. The bounded density controls the logarithmic singularity at zero. Thus the normalized law satisfies the filtration criterion. A log-concave survival with S(0)=1 has the weak inequality because increments of log S decrease. With density positive on (0,∞), equality everywhere forces the continuous equation S(x+s)=S(x)S(s), whose only such survival is exponential. Lattice applications must still justify empirical logarithmic tails, recovery and the terminal enumeration. A limiting law alone does not bound the smallest sampled eigenvalue.

[Uniform complexity as the secondary weight vanishes, the single-filter application, and code submodules](VANISHING_FILTER_WEIGHT_SVP.md) · [Exact native shell replay](../code/experiments/integral_filter_certificate.gp)

**Hidden single-filter follow-up.** The [ratio-to-sum theorem](HIDDEN_RANDOM_PRINCIPAL_IDEAL_SVP.md) now covers pure centered filters, including unmodified fair signs and centered ternary coefficients. It uses an arithmetic residue of the ratio, independent of the original coefficient residue.
